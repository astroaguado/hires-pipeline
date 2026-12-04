#!/usr/bin/env python3
"""Local manual continuum proof of concept; production inputs are read-only."""
from pathlib import Path
import sys,json,hashlib,argparse,threading,copy,datetime
from http.server import ThreadingHTTPServer,BaseHTTPRequestHandler
from urllib.parse import urlparse,parse_qs
import numpy as np
import review
import rv_interactive
import lab
import detector_review
import exposure_continuum
from astropy.io import fits
from scipy.interpolate import LSQUnivariateSpline, PchipInterpolator
from scipy.ndimage import binary_dilation
ROOT=Path('/home/aguado/Desktop/HIRES_definitivo/objects/DESI')
SHARED=Path('/home/aguado/Desktop/HIRES_keck_shared');sys.path.insert(0,str(SHARED))
import hires_postprocess as pp
import hires_frozen_merge as fm
HERE=Path(__file__).resolve().parent
OBJECTS={'83069':'DESI_83069','9103':'9103'}
CACHE={};LOCK=threading.RLock()
DEFAULT=dict(degree=3,low=1.5,high=3.,iterations=5,masks=[],cuts=[],method="polynomial",pieces=4,median_bin=1,grow=0,windows=[],included=True,accepted=False)

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def get(obj,ccd):
 if obj not in OBJECTS or ccd not in (1,2,3):raise ValueError('Unknown object or CCD')
 key=(obj,ccd)
 if key in CACHE:return CACHE[key]
 setup=next((ROOT/OBJECTS[obj]).glob('setup*'));src=next((setup/'processed').glob(f'*coadd_ccd{ccd}.fits'))
 with fits.open(src) as h:
  w,f,e=[np.array(h[k].data,float) for k in ['WAVE','FLUX','ERR']];header=h[0].header.copy();exp=np.array(h['EXPERIMENTAL'].data) if 'EXPERIMENTAL' in h else np.zeros_like(f,dtype='uint8')
 w,f,e=pp.trim_orders(w,f,e,edge_trim=100)
 out=setup/'experiments/interactive_continuum_poc';out.mkdir(parents=True,exist_ok=True)
 path=out/f'session_ccd{ccd}.json';sha=digest(src)
 if path.exists():
  session=json.loads(path.read_text())
  if session['source_sha256']!=sha:raise ValueError('Input coadd changed. Archived session cannot be applied to this file.')
 else:
  orders=[]
  for ff,ee in zip(f,e):
   cfg=copy.deepcopy(DEFAULT);g=np.isfinite(ff+ee)&(ee>0);cfg['included']=bool(g.sum()>30 and np.median(ff[g]/ee[g])>=2);orders.append(cfg)
  session=dict(version=1,source=str(src),source_sha256=sha,edge_trim=100,orders=orders)
 data=dict(w=w,f=f,e=e,header=header,experimental=exp,session=session,path=path,out=out,src=src)
 CACHE[key]=data;return data

def config(p):
 d=int(p['degree']);it=int(p['iterations']);lo=float(p['low']);hi=float(p['high'])
 if not (0<=d<=9 and 1<=it<=30 and .1<=lo<=20 and .1<=hi<=20):raise ValueError('Parameters outside allowed range')
 intervals={}
 for key in ('masks','cuts'):
  intervals[key]=[[float(a),float(b)] for a,b in p.get(key,[])]
  if len(intervals[key])>100 or any(not np.isfinite([a,b]).all() or a>=b for a,b in intervals[key]):raise ValueError('Invalid '+key)
 method=p.get('method','polynomial');pieces=int(p.get('pieces',4));median_bin=int(p.get('median_bin',1));grow=int(p.get('grow',0))
 if method not in ('polynomial','spline','manual') or not (1<=pieces<=20 and 1<=median_bin<=200 and 0<=grow<=100):raise ValueError('Invalid model, spline pieces, median bin or grow')
 windows=[]
 for window in p.get('windows',[]):
  a,b=float(window['lo']),float(window['hi']);x=window.get('x');y=window.get('y')
  if not np.isfinite([a,b]).all() or a>=b:raise ValueError('Invalid continuum window')
  x=None if x is None else float(x);y=None if y is None else float(y)
  if x is not None and (not np.isfinite(x) or not a<=x<=b):raise ValueError('Anchor wavelength must remain inside its window')
  if y is not None and (not np.isfinite(y) or y<=0):raise ValueError('Anchor flux must be positive')
  windows.append(dict(lo=a,hi=b,x=x,y=y))
 if len(windows)>100:raise ValueError('Too many continuum windows')
 return dict(joint=lab.correction_config(p.get("joint")),combination=review.settings(p),method=method,pieces=pieces,median_bin=median_bin,grow=grow,windows=windows,degree=d,iterations=it,low=lo,high=hi,**intervals,included=bool(p.get('included',True)),accepted=bool(p.get('accepted',False)))

def interval_mask(w,intervals):
 mask=np.zeros_like(w,dtype=bool)
 for a,b in intervals:mask|=(w>=a)&(w<=b)
 return mask

def fitting_points(w,f,e,keep,size):
 # Never bin across a masked pixel, cut, missing value or detector gap.
 ids=np.flatnonzero(keep);groups=[]
 if size==1:
  ids=ids[np.argsort(w[ids])];return w[ids],f[ids],e[ids]
 for run in np.split(ids,np.flatnonzero(np.diff(ids)>1)+1):
  groups.extend(run[k:k+size] for k in range(0,len(run),size) if len(run[k:k+size]))
 ax=[];ay=[];ae=[]
 for g in groups:
  ax.append(np.median(w[g]));ay.append(np.median(f[g]))
  ae.append(float(e[g[0]]) if len(g)==1 else 1.2533*np.sqrt(np.sum(e[g]**2))/len(g))
 order=np.argsort(ax)
 return np.asarray(ax)[order],np.asarray(ay)[order],np.asarray(ae)[order]

def fit(w,f,e,p):
 p=config(p);cut=interval_mask(w,p['cuts']);good=np.isfinite(w+f+e)&(e>0)&~cut;eligible=good&~interval_mask(w,p['masks'])
 if eligible.sum()<4:raise ValueError('Too few usable continuum points')
 lo,hi=np.min(w[good]),np.max(w[good]);mid=(lo+hi)/2;scale=max((hi-lo)/2,1e-10);keep=eligible.copy();anchors=[]
 if p['method']=='manual':
  if len(p['windows'])<2:raise ValueError('Manual mode: draw at least two continuum windows')
  keep=np.zeros_like(good)
  for i,window in enumerate(p['windows']):
   g=eligible&(w>=window['lo'])&(w<=window['hi'])
   if g.sum()<3:raise ValueError(f'Continuum window {i+1} needs at least three usable pixels')
   x=float(np.median(w[g])) if window['x'] is None else window['x'];y=float(np.median(f[g])) if window['y'] is None else window['y']
   if y<=0:raise ValueError(f'Continuum window {i+1} has non-positive flux; adjust or remove it')
   anchors.append(dict(index=i,x=x,y=y,overridden=window['x'] is not None or window['y'] is not None));keep|=g
  ordered=sorted(anchors,key=lambda a:a['x']);ax=np.array([a['x'] for a in ordered]);ay=np.array([a['y'] for a in ordered])
  if (np.diff(ax)<=0).any():raise ValueError('Manual anchors must have distinct wavelengths')
  c=PchipInterpolator(ax,ay)(np.clip(w,ax[0],ax[-1]));support=(ax[0],ax[-1]);npoints=len(ax)
 else:
  required=p['degree']+4 if p['method']=='polynomial' else p['pieces']+6
  knots=None
  def model(selected):
   nonlocal knots
   xx,yy,ee=fitting_points(w,f,e,selected,p['median_bin'])
   if len(xx)<required:raise ValueError('Too few fitting bins: reduce degree/pieces or median bin size')
   if p['method']=='polynomial':
    coefficients=np.polynomial.legendre.legfit((xx-mid)/scale,yy,p['degree'],w=1/ee)
    values=np.polynomial.legendre.legval((w-mid)/scale,coefficients)
   else:
    # Fixed knot locations throughout rejection; no adaptive knot proliferation.
    if knots is None:knots=np.quantile(xx,np.linspace(0,1,p['pieces']+1)[1:-1])
    try:
     curve=LSQUnivariateSpline(xx,yy,knots,w=1/ee,k=3,bbox=[lo,hi],check_finite=True)
    except ValueError as exc:raise ValueError('Spline lacks support: reduce pieces or revise fit masks') from exc
    values=curve(np.where(np.isfinite(w),w,lo))
   return values,xx,yy
  for _ in range(p['iterations']):
   c,ax,ay=model(keep);z=(f-c)/e;center=np.median(z[keep]);scatter=max(1.,1.4826*np.median(abs(z[keep]-center)))
   rejected=keep&((z-center < -p['low']*scatter)|(z-center > p['high']*scatter))
   if p['grow'] and rejected.any():rejected=binary_dilation(rejected,iterations=p['grow'])
   new=keep&~rejected
   if np.array_equal(new,keep):break
   try:model(new)
   except ValueError:break
   keep=new
  c,ax,ay=model(keep);support=(min(w[keep]),max(w[keep]));npoints=len(ax)
 c=lab.apply_joint(w,f,e,p,c)
 safe=good&np.isfinite(c)&(c>0);nf=np.divide(f,c,out=np.full_like(f,np.nan),where=safe);ne=np.divide(e,c,out=np.full_like(e,np.nan),where=safe)
 outside=good&((w<support[0])|(w>support[1]))
 return dict(continuum=c,norm=nf,error=ne,cut=cut,keep=keep,good=good,outside=outside,invalid=int((good&~safe).sum()),nfit=int(keep.sum()),extrapolated=int(outside.sum()),anchors=anchors,npoints=npoints,method=p['method'])

def array(a):return [float(v) if np.isfinite(v) else None for v in a]
def payload(obj,ccd,order,params=None):
 d=get(obj,ccd)
 if not 0<=order<len(d['w']):raise ValueError('Unknown order')
 p=config(params or d['session']['orders'][order]);
 if d['session'].get('rv_overrides'):p['combination']['enabled']=True
 w,f,e,_=review.inputs(sys.modules[__name__],obj,ccd,order,p)
 try:
  result=fit(w,f,e,p);fit_error=None
 except ValueError as exc:
  result=dict(continuum=np.full_like(f,np.nan),norm=np.full_like(f,np.nan),keep=np.zeros_like(f,bool),invalid=int(np.isfinite(f).sum()),nfit=0,extrapolated=0);fit_error=str(exc)
 neighbors=[]
 for j in [order-1,order+1]:
  if 0<=j<len(d['w']) and d['session']['orders'][j]['included']:
   try:
    nw,nf,ne,_=review.inputs(sys.modules[__name__],obj,ccd,j,d['session']['orders'][j]);q=fit(nw,nf,ne,d['session']['orders'][j]);g=np.isfinite(w);sel=np.isfinite(d['w'][j])&(d['w'][j]>=min(w[g]))&(d['w'][j]<=max(w[g]));neighbors.append(dict(order=j+1,w=array(d['w'][j][sel]),f=array(q['norm'][sel])))
   except ValueError:pass
 return dict(rv_active=bool(d['session'].get('rv_overrides')),anchors=result.get('anchors',[]),npoints=result.get('npoints',0),cut_pixels=int(interval_mask(w,p['cuts']).sum()),fit_error=fit_error,object=obj,ccd=ccd,order=order,total=len(d['w']),params=p,w=array(w),f=array(f),c=array(result['continuum']),norm=array(result['norm']),keep=result['keep'].tolist(),neighbors=neighbors,invalid=result['invalid'],nfit=result['nfit'],extrapolated=result['extrapolated'],reviewed=sum(x['accepted'] for x in d['session']['orders']),session=str(d['path']))

def save(obj,ccd,order,p):
 d=get(obj,ccd);p=config(p)
 if d['session'].get('rv_overrides') and not p['combination']['enabled']:raise ValueError('Active RV overrides require CCD recombination')
 if not 0<=order<len(d['w']):raise ValueError('Unknown order')
 if p['accepted'] and p['included']:
  w,f,e,_=review.inputs(sys.modules[__name__],obj,ccd,order,p);r=fit(w,f,e,p)
  if r['invalid']:raise ValueError('Cannot accept: continuum is non-positive on measured pixels')
 if p['combination']['enabled']:
  sources=review.load(sys.modules[__name__],obj,ccd)['sources']
  for path,sha in sources.items():
   if digest(Path(path))!=sha:raise ValueError('Exposure source changed: '+path)
  d['session']['exposure_sources']=sources
 history=d['session'].setdefault('history',[])
 history.append(dict(time=datetime.datetime.now(datetime.timezone.utc).isoformat(),order=order+1,before=copy.deepcopy(d['session']['orders'][order]),after=copy.deepcopy(p),reason=p['combination']['reason']))
 d['session']['orders'][order]=p
 d['session']['version']=5
 tmp=d['path'].with_suffix('.tmp');tmp.write_text(json.dumps(d['session'],indent=2));tmp.replace(d['path'])
 return dict(saved=str(d['path']))

def export(obj,ccd):
 d=get(obj,ccd)
 if digest(d['src'])!=d['session']['source_sha256']:raise ValueError('Source coadd changed; reload/review required')
 pending=[i+1 for i,p in enumerate(d['session']['orders']) if not p['accepted']]
 if pending:raise ValueError('Review or exclude every order first. Pending: '+str(pending))
 keep=np.array([p['included'] for p in d['session']['orders']]);ids=np.flatnonzero(keep)
 if not len(ids):raise ValueError('No included orders')
 n,r,data,ids,errors,recombined=review.merged(sys.modules[__name__],obj,ccd)
 if errors:raise ValueError('Included orders failed: '+str(errors))
 ids=np.array(ids)
 fits_=[fit(*review.inputs(sys.modules[__name__],obj,ccd,int(i),d['session']['orders'][i])[:3],d['session']['orders'][i]) for i in ids]
 for con in recombined:
  if con is not None:
   for path,sha in con['sources'].items():
    if digest(Path(path))!=sha:raise ValueError('Exposure input changed: '+path)
 tests=fm.line_checks(n,data,r);bias=max((abs(t['area_bias']) for t in tests),default=0)
 folder=d['out']/('export_'+datetime.datetime.now().strftime('%Y%m%d_%H%M%S_%f'));folder.mkdir()
 target=folder/d['src'].name.replace('coadd','final');rv_hdu=None
 if d['session'].get('rv_overrides'):
  n['header']=n['header'].copy();rv_hdu,rv_report=rv_interactive.export_metadata(sys.modules[__name__],obj,ccd,n['header'])
  (folder/'rv_strategy.json').write_text(json.dumps(rv_report,indent=2))
 fm.write(target,d['src'],n,r)
 with fits.open(target,mode='update') as hd:
  hd[0].header['TESTONLY']=True;hd[0].header['CNORM']='Interactive per-order models; see session.json';hd[0].header['MERGEALG']='MANUAL_IVAR';hd[0].header['QASTATUS']='PASS_TRANSFER' if bias<.02 else 'FAIL_TRANSFER';hd[0].header['MAXEWERR']=bias;hd[0].add_checksum()
  cuts=np.array([interval_mask(w,config(p)['cuts']) for w,p in zip(d['w'],d['session']['orders'])],dtype='uint8')
  hd[0].header['USERCUT']=bool(cuts.any())
  if rv_hdu is not None:hd.append(rv_hdu)
  hd[0].header['RVEDIT']=bool(d['session'].get('rv_overrides'))
  hd[0].header['RECOADD']=any(x is not None for x in recombined)
  hd[0].header['COVNOTE']='Rebin covariance propagated; extraction/continuum covariance unknown'
  hd[0].header['NCUTPIX']=int(cuts.sum())
  hd.append(fits.ImageHDU(cuts,name='USER_CUT'))
  hd['USER_CUT'].header['ORDERMAP']='Original coadd row numbering, all orders'
  hd.append(fits.ImageHDU(ids.astype('int32')+1,name='ORDER_ID'))
  hd['ORDER_ID'].header['COMMENT']='1-based source order for each ORDER_WAVE row'
  for extension in hd:extension.add_checksum()
 (folder/'continuum_models.json').write_text(json.dumps([dict(order=int(i+1),params=config(d['session']['orders'][i]),anchors=r['anchors'],fit_points=r['npoints'],extrapolated_pixels=r['extrapolated']) for i,r in zip(ids,fits_)],indent=2))
 (folder/'software_provenance.json').write_text(json.dumps({str(path):digest(path) for path in [HERE/'app.py',HERE/'review.py',HERE/'rv_interactive.py',HERE/'lab.py',HERE/'detector_review.py',Path(fm.__file__),SHARED/'hires_handle_base.py',SHARED/'hires_coadd_scaling.py']},indent=2))
 (folder/'exposure_provenance.json').write_text(json.dumps([dict(order=int(i+1),sources=con['sources'],scaling=con['scaling'],exposures=con['metadata'],accepted_per_pixel=con['count'].tolist(),rejected_per_exposure=con['rejected'].sum(1).tolist()) for i,con in zip(ids,recombined) if con is not None],indent=2))
 (folder/'session.json').write_text(json.dumps(d['session'],indent=2));(folder/'merge_validation.json').write_text(json.dumps(dict(max_line_area_bias=bias,checks=tests,continuum_uncertainty_included=False),indent=2))
 return dict(file=str(target),max_line_area_bias=bias,message='Experimental export. '+('Merge transfer passed.' if bias<.02 else 'WARNING: merge transfer FAILED; do not adopt.'))

class Handler(BaseHTTPRequestHandler):
 def log_message(self,*args):pass
 def send(self,obj,status=200):
  raw=json.dumps(obj,allow_nan=False).encode();self.send_response(status);self.send_header('Content-Type','application/json');self.send_header('Content-Length',str(len(raw)));self.end_headers();self.wfile.write(raw)
 def do_GET(self):
  try:
   u=urlparse(self.path)
   if u.path in ('/','/review.js','/rv.js','/lab.js','/exposure_continuum.js'):
    b=(HERE/('index.html' if u.path=='/' else u.path[1:])).read_bytes();self.send_response(200);self.send_header('Content-Type','text/html; charset=utf-8' if u.path=='/' else 'text/javascript');self.end_headers();self.wfile.write(b);return
   if u.path!='/api/order':self.send({'error':'Not found'},404);return
   q=parse_qs(u.query)
   with LOCK:r=payload(q['object'][0],int(q['ccd'][0]),int(q['order'][0]))
   self.send(r)
  except Exception as e:self.send({'error':str(e)},400)
 def do_POST(self):
  try:
   if self.headers.get('Origin') not in (None,'http://'+self.headers.get('Host','')):raise ValueError('Cross-origin request refused')
   if not self.headers.get('Content-Type','').startswith('application/json'):raise ValueError('JSON required')
   length=int(self.headers.get('Content-Length',0))
   if length>100000:raise ValueError('Request too large')
   p=json.loads(self.rfile.read(length));obj=p['object'];ccd=int(p['ccd'])
   with LOCK:
    if self.path=='/api/preview':r=payload(obj,ccd,int(p['order']),p['params'])
    elif self.path=='/api/save':r=save(obj,ccd,int(p['order']),p['params'])
    elif self.path=='/api/export':r=export(obj,ccd)
    elif self.path=='/api/overview':r=review.overview(sys.modules[__name__],obj,ccd,int(p['order']),config(p['params']))
    elif self.path=='/api/exposures':r=review.exposure_payload(sys.modules[__name__],obj,ccd,int(p['order']),config(p['params']))
    elif self.path=='/api/history':r=dict(history=get(obj,ccd)['session'].get('history',[]))
    elif self.path=='/api/rv/overview':r=rv_interactive.overview(sys.modules[__name__],obj,ccd,p.get('exposure'),bool(p.get('pixel_ccf',True)))
    elif self.path=='/api/rv/calculate':r=rv_interactive.calculate(sys.modules[__name__],obj,ccd,p['exposure'],p['settings'])
    elif self.path=='/api/rv/adopt':r=rv_interactive.adopt(sys.modules[__name__],obj,ccd,p['token'],p['choice'],p['reason'])
    elif self.path=='/api/rv/restore':r=rv_interactive.restore(sys.modules[__name__],obj,ccd,p['exposure'])
    elif self.path=='/api/individual/preview':r=exposure_continuum.preview(sys.modules[__name__],obj,ccd,int(p['order']),p.get('exposure'),p.get('params'),p.get('reference'))
    elif self.path=='/api/individual/accept':r=exposure_continuum.accept(sys.modules[__name__],obj,ccd,p['token'])
    elif self.path=='/api/individual/combine':r=exposure_continuum.combine(sys.modules[__name__],obj,ccd,int(p['order']),bool(p.get('export',False)))
    elif self.path=='/api/lab/capture':r=lab.capture(sys.modules[__name__],obj,ccd,int(p['order']),p['params'],p['slot'],p.get('label',''))
    elif self.path=='/api/lab/compare':r=lab.compare(sys.modules[__name__],obj,ccd)
    elif self.path=='/api/lab/quality':r=lab.quality(sys.modules[__name__],obj,ccd,int(p['order']),p['params'])
    elif self.path=='/api/lab/triage':r=lab.triage(sys.modules[__name__],obj,ccd,int(p['order']),p['state'],p.get('note',''))
    elif self.path=='/api/lab/joint':r=lab.joint(sys.modules[__name__],obj,ccd,int(p['order']),int(p['neighbor']),p['params'],p['windows'],p['strength'],p['prior'])
    elif self.path=='/api/lab/apply':r=lab.apply(sys.modules[__name__],obj,ccd,p['token'])
    elif self.path=='/api/lab/sensitivity':r=lab.sensitivity(sys.modules[__name__],obj,ccd,int(p['order']),p['params'],p['lo'],p['hi'],p['fraction'])
    elif self.path=='/api/lab/scaling':r=lab.scaling(sys.modules[__name__],obj,ccd,int(p['order']),p['params'],p['exposure'],p.get('exclude',[]),p['degree'],p['bins'])
    elif self.path=='/api/lab/detector':r=detector_review.inspect(sys.modules[__name__],obj,ccd,int(p['order']),p['params'],p['exposure'],p['wavelength'])
    else:raise ValueError('Unknown action')
   self.send(r)
  except Exception as e:self.send({'error':str(e)},400)
if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('--port',type=int,default=8765);args=parser.parse_args();print(f'Open http://127.0.0.1:{args.port}',flush=True);ThreadingHTTPServer(('127.0.0.1',args.port),Handler).serve_forever()
