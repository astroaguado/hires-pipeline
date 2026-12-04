"""Independent, explicit per-exposure continuum review. Experimental only."""
import copy, json, uuid
import numpy as np
from scipy.sparse import diags
from astropy.io import fits
import review, lab, rv_interactive
TRIALS={}

def clean(a,p,inherit=False):
 p=a.config(p);p['joint']=None;p['combination']=review.settings({});p['accepted']=False
 if inherit:
  p['included']=True
  for win in p['windows']:win['x']=None;win['y']=None
 return p

def inputs(a,obj,ccd,order):
 d=a.get(obj,ccd);src=rv_interactive.active(a,obj,ccd,review.load(a,obj,ccd));w=d['w'][order];finite=w[np.isfinite(w)];lo,hi=finite.min(),finite.max();rows={}
 for name,arms in sorted(src['rest'].items()):
  if src['arm'] not in arms:continue
  q=arms[src['arm']];overlaps=[]
  for wave in q['wave']:
   v=wave[np.isfinite(wave)];overlaps.append(max(0,min(hi,v.max())-max(lo,v.min())) if len(v) else 0)
  i=int(np.argmax(overlaps))
  if overlaps[i]<.5*(hi-lo):continue
  sw=q['wave'][i].copy();sf=q['flux'][i].copy();se=q['err'][i].copy()
  # Same supported coadd footprint, without interpolating the exposure before fitting.
  _,valid=review.linear_operator(w,d['f'][order],d['e'][order],sw)
  sf[~valid]=np.nan;se[~valid]=np.nan
  rows[name]=dict(w=sw,f=sf,e=se,source_order=i+1,signature=lab.data_signature(sw,sf,se))
 if not rows:raise ValueError('No matching exposure orders in this setup')
 return d,src,rows

def state(d,order):return d['session'].get('individual_continua',{}).get(str(order),{})

def preview(a,obj,ccd,order,exposure=None,params=None,reference=None):
 d,src,rows=inputs(a,obj,ccd,order);names=list(rows);s=state(d,order);reference=reference or s.get('reference') or names[0]
 if reference not in rows:raise ValueError('Reference exposure has no matching order')
 exposure=exposure or reference
 if exposure not in rows:raise ValueError('Exposure has no matching order')
 saved=s.get('recipes',{}).get(exposure);ref=s.get('recipes',{}).get(reference);row=rows[exposure]
 if params is not None:p=clean(a,params);origin='Edited proposal'
 elif saved and saved['signature']==row['signature']:p=clean(a,saved['params']);origin='Previously accepted for this exposure'
 elif exposure!=reference and ref and ref['signature']==rows[reference]['signature']:
  p=clean(a,ref['params'],True);origin='Inherited from '+reference
 else:p=clean(a,d['session']['orders'][order],True);origin='Initial editor recipe; reference not yet accepted'
 error=None;q=None
 try:
  q=a.fit(row['w'],row['f'],row['e'],p)
  if q['invalid']:raise ValueError('Non-positive continuum')
 except ValueError as exc:error=str(exc)
 coverage=[]
 for win in p['windows']:
  g=np.isfinite(row['f']+row['e'])&(row['w']>=win['lo'])&(row['w']<=win['hi'])
  if g.sum()<3:coverage.append('Continuum window outside usable coverage')
 if coverage:error='; '.join(coverage)
 if not p['included']:error=None
 token=None
 if not error:
  token=uuid.uuid4().hex;TRIALS[token]=dict(object=obj,ccd=ccd,order=order,exposure=exposure,reference=reference,params=p,signature=row['signature'],session=lab.signature(d['session']))
  while len(TRIALS)>40:TRIALS.pop(next(iter(TRIALS)))
 return dict(exposures=names,exposure=exposure,reference=reference,source_order=row['source_order'],params=p,origin=origin,error=error,token=token,w=a.array(row['w']),flux=a.array(row['f']),continuum=a.array(q['continuum']) if q else [],norm=a.array(q['norm']) if q else [],reviewed=[n for n,r in s.get('recipes',{}).items() if n in rows and r['signature']==rows[n]['signature']],session=str(d['path']))

def accept(a,obj,ccd,token):
 t=TRIALS.get(token)
 if not t or (t['object'],t['ccd'])!=(obj,ccd):raise ValueError('Preview this exposure again')
 d,src,rows=inputs(a,obj,ccd,t['order'])
 if lab.signature(d['session'])!=t['session'] or rows[t['exposure']]['signature']!=t['signature']:raise ValueError('Inputs or session changed; preview again')
 lab.check_sources(a,d,dict(d['session'],exposure_sources=src['sources']))
 s=copy.deepcopy(d['session']);o=s.setdefault('individual_continua',{}).setdefault(str(t['order']),{'recipes':{}});o['reference']=t['reference'];o['recipes'][t['exposure']]=dict(params=t['params'],signature=t['signature'],source_order=rows[t['exposure']]['source_order'],inherited_reference=t['reference']);s['exposure_sources']=src['sources'];lab.persist(d,s)
 names=list(rows);pending=[n for n in names if n not in o['recipes'] or o['recipes'][n]['signature']!=rows[n]['signature']]
 return dict(next=pending[0] if pending else t['exposure'],complete=not pending,message='Accepted only in the experimental per-exposure recipe.')

def combine(a,obj,ccd,order,export=False):
 d,src,rows=inputs(a,obj,ccd,order);s=state(d,order);recipes=s.get('recipes',{});w=d['w'][order];ff=[];vv=[];covs=[]
 for name,row in rows.items():
  r=recipes.get(name)
  if not r or r['signature']!=row['signature']:raise ValueError('Review required: '+name)
  p=clean(a,r['params'])
  if not p['included']:continue
  q=a.fit(row['w'],row['f'],row['e'],p)
  if q['invalid']:raise ValueError('Invalid continuum: '+name)
  op,g=review.linear_operator(row['w'],q['norm'],q['error'],w);f=op@np.nan_to_num(q['norm']);cv=(op@diags(np.nan_to_num(q['error'],nan=0)**2)@op.T).tocsr();v=cv.diagonal();f[~g]=np.nan;v[~g]=np.nan;ff.append(f);vv.append(v);covs.append(cv)
 if not ff:raise ValueError('All exposures excluded')
 f=np.array(ff);v=np.array(vv);cfg=review.settings(d['session']['orders'][order]);good=np.isfinite(f+v)&(v>0);keep=review.reject(f,v,good,cfg['low'],cfg['high'],cfg['iterations']);iv=np.divide(1,v,out=np.zeros_like(v),where=keep);den=iv.sum(0);alpha=np.divide(iv,den,out=np.zeros_like(iv),where=den>0);flux=(np.nan_to_num(f)*alpha).sum(0);cv=sum(diags(x)@c@diags(x) for x,c in zip(alpha,covs));err=np.sqrt(cv.diagonal());flux[den<=0]=np.nan;err[den<=0]=np.nan
 out=dict(w=a.array(w),flux=a.array(flux),error=a.array(err),count=keep.sum(0).tolist(),message='Independent normalized-exposure coadd; continuum uncertainty is not propagated. Existing coadd and main editor unchanged.')
 if export:
  lab.check_sources(a,d,dict(d['session'],exposure_sources=src['sources']));folder=d['out']/('individual_coadd_'+uuid.uuid4().hex[:12]);folder.mkdir();path=folder/f'order{order+1:02d}_ccd{ccd}.fits';hdr=fits.Header();hdr['TESTONLY']=True;hdr['ORDER']=order+1;hdr['NEXPOS']=len(ff);hdr['CONTERR']=False
  hd=[fits.PrimaryHDU(header=hdr)]+[fits.ImageHDU(data,name=name) for name,data in [('WAVE',w),('FLUX',flux),('ERR',err),('COUNT',keep.sum(0)),('COVDIAG1',cv.diagonal(1))]];fits.HDUList(hd).writeto(path,checksum=True);(folder/'recipes.json').write_text(json.dumps(dict(order=order+1,recipes=s,sources=src['sources'],rejection=cfg,software={n:a.digest(a.HERE/n) for n in ['app.py','review.py','exposure_continuum.py']}),indent=2));out['file']=str(path)
 return out
