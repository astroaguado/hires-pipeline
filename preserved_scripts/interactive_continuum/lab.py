"""Experimental QA, immutable recipe captures and coupled continuum trials."""
import copy,hashlib,json,uuid,datetime,contextlib
from pathlib import Path
import numpy as np
import review
TRIALS={}

def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def signature(value):return hashlib.sha256(json.dumps(value,sort_keys=True,allow_nan=False).encode()).hexdigest()
def data_signature(*arrays):
 h=hashlib.sha256()
 for arr in arrays:
  x=np.asarray(arr,dtype='<f8').copy();x[~np.isfinite(x)]=np.nan;h.update(str(x.shape).encode());h.update(x.tobytes())
 return h.hexdigest()
def model_signature(p):
 p=copy.deepcopy(p)
 for k in ('accepted','included','joint'):p.pop(k,None)
 p.get('combination',{}).pop('reason',None)
 return signature(p)
def correction_config(value):
 if not value:return None
 c=copy.deepcopy(value);coeff=np.asarray(c['coeff'],float);lo,hi=map(float,c['domain'])
 if len(coeff) not in (1,2,3) or not np.isfinite(coeff).all() or not np.isfinite([lo,hi]).all() or hi<=lo:raise ValueError('Invalid smooth correction')
 if np.max(abs(coeff))>2:raise ValueError('Excessive smooth correction')
 c['coeff']=coeff.tolist();c['domain']=[lo,hi]
 return c

def factor(w,c):
 lo,hi=c['domain'];x=2*(np.clip(w,lo,hi)-lo)/(hi-lo)-1
 return np.exp(np.polynomial.polynomial.polyval(x,c['coeff']))

def apply_joint(w,f,e,p,c):
 j=p.get('joint')
 if not j:return c
 if j['base_params']!=model_signature(p) or j['base_data']!=data_signature(w,f,e):raise ValueError('Joint fit is stale: remove it and recompute after input/model changes')
 return c*factor(w,j)

@contextlib.contextmanager
def workspace(d,session):
 old=d['session'];d['session']=session
 try:yield
 finally:d['session']=old

def check_sources(a,d,session):
 if a.digest(d['src'])!=session['source_sha256']:raise ValueError('Source coadd changed')
 sources=dict(session.get('exposure_sources',{}))
 for rec in session.get('rv_overrides',{}).values():sources.update(rec.get('sources',{}))
 for path,sha in sources.items():
  if a.digest(Path(path))!=sha:raise ValueError('Source changed: '+path)

def captures(a,obj,ccd):
 d=a.get(obj,ccd);folder=d['out']/f'recipes_ccd{ccd}';index=folder/'slots.json'
 return folder,json.loads(index.read_text()) if index.exists() else {}

def capture(a,obj,ccd,order,p,slot,label):
 if slot not in ('A','B'):raise ValueError('Choose A or B')
 d=a.get(obj,ccd);session=copy.deepcopy(d['session']);session['orders'][order]=a.config(p);check_sources(a,d,session)
 folder,index=captures(a,obj,ccd);folder.mkdir(exist_ok=True);name=slot+'_'+uuid.uuid4().hex+'.json';record=dict(time=stamp(),label=str(label)[:150],session=session,software={str(path):a.digest(path) for path in [a.HERE/'app.py',Path(__file__),a.HERE/'review.py',a.HERE/'rv_interactive.py']})
 (folder/name).write_text(json.dumps(record,indent=2));index[slot]=name;tmp=folder/'slots.tmp';tmp.write_text(json.dumps(index));tmp.replace(folder/'slots.json')
 return dict(slot=slot,label=record['label'],file=str(folder/name),message='Captured experimental recipe; current workspace unchanged.')

def compare(a,obj,ccd):
 d=a.get(obj,ccd);folder,index=captures(a,obj,ccd)
 if not all(s in index for s in ('A','B')):raise ValueError('Capture both A and B first')
 result={}
 for slot in ('A','B'):
  rec=json.loads((folder/index[slot]).read_text());check_sources(a,d,rec['session'])
  if any(a.digest(Path(path))!=sha for path,sha in rec['software'].items()):raise ValueError('Recipe code changed; capture fresh A/B recipes for a consistent comparison')
  with workspace(d,rec['session']):n,r,data,ids,errors,_=review.merged(a,obj,ccd)
  result[slot]=dict(w=a.array(r['wave']),flux=a.array(r['flux']),error=a.array(r['err']),count=r['norder'].tolist(),label=rec['label'],time=rec['time'],errors=errors,rv_overrides=rec['session'].get('rv_overrides',{}),settings=rec['session']['orders'])
 aa,bb=result['A'],result['B'];wa=np.array(aa['w']);fa=np.array(aa['flux'],float);fb=np.array(bb['flux'],float);eb=np.array(bb['error'],float)
 op,valid=review.linear_operator(np.array(bb['w']),fb,eb,wa);diff=fa-op@np.nan_to_num(fb);valid&=np.isfinite(fa);diff[~valid]=np.nan
 result['difference']=dict(w=a.array(wa),flux=a.array(diff),median=float(np.nanmedian(diff)) if valid.any() else None,rms=float(np.sqrt(np.nanmean(diff**2))) if valid.any() else None,pixels=int(valid.sum()))
 return result

def quality(a,obj,ccd,order,p):
 d=a.get(obj,ccd);names=set();cells=[];summaries=[]
 for i,saved in enumerate(d['session']['orders']):
  cfg=a.config(p if i==order else saved);issues=[]
  try:
   con=review.contributions(a,obj,ccd,i,cfg);f=con['individual'];v=con['var'];keep=con['keep'];iv=np.divide(1,v,out=np.zeros_like(v),where=keep);sumiv=iv.sum(0);sumf=(iv*np.nan_to_num(f)).sum(0)
   for j,name in enumerate(con['names']):
    names.add(name);g=np.isfinite(f[j]+v[j])&(v[j]>0);count=int(g.sum());den=sumiv-iv[j];other=np.divide(sumf-iv[j]*np.nan_to_num(f[j]),den,out=np.full(len(den),np.nan),where=den>0);varother=np.divide(1,den,out=np.full(len(den),np.nan),where=den>0);valid=g&(con['count']-keep[j]>=2)&np.isfinite(other)
    sn=float(np.median(f[j,g]/np.sqrt(v[j,g]))) if count else None;dis=float(np.median(abs((f[j,valid]-other[valid])/np.sqrt(v[j,valid]+varother[valid])))) if valid.any() else None
    rejected=float(con['rejected'][j].sum()/max(count,1));masked=float((con['masked'][j]&g).sum()/max(count,1));flags=[]
    if sn is None or sn<3:flags.append('low SNR')
    if dis is not None and dis>3:flags.append('disagreement')
    if rejected>.1:flags.append('rejection >10%')
    if count<.5*np.isfinite(d['w'][i]).sum():flags.append('low coverage')
    cells.append(dict(order=i+1,exposure=name,snr=sn,disagreement=dis,rejected=rejected,masked=masked,flags=flags));issues.extend(flags)
   w,f,e,_=review.inputs(a,obj,ccd,i,cfg);fit=a.fit(w,f,e,cfg)
   if fit['invalid']:issues.append('invalid continuum')
  except ValueError as exc:issues.append(str(exc))
  triage=d['session'].get('triage',{}).get(str(i),dict(state='pending',note=''))
  summaries.append(dict(order=i+1,issues=sorted(set(issues)),included=cfg['included'],accepted=cfg['accepted'],**triage))
 return dict(exposures=sorted(names),orders=summaries,cells=cells,note='Heuristic flags, not automatic exclusions. Disagreement uses other surviving exposures only; at least two are required. QA checked does not approve a continuum for export.')

def triage(a,obj,ccd,order,state,note):
 if state not in ('pending','checked','doubtful','excluded'):raise ValueError('Invalid QA state')
 d=a.get(obj,ccd)
 if not 0<=order<len(d['w']):raise ValueError('Unknown order')
 s=copy.deepcopy(d['session']);rec=dict(state=state,note=str(note)[:1500]);s.setdefault('triage',{})[str(order)]=rec
 if state=='excluded':s['orders'][order]['included']=False;s['orders'][order]['accepted']=False
 s.setdefault('qa_history',[]).append(dict(time=stamp(),order=order+1,**rec));persist(d,s)
 return dict(message='Experimental QA note saved. Excluded orders still require explicit review for export.')

def persist(d,s):
 tmp=d['path'].with_suffix('.tmp');tmp.write_text(json.dumps(s,indent=2));tmp.replace(d['path']);d['session']=s

def register(d,kind,configs,extra):
 token=uuid.uuid4().hex;TRIALS[token]=dict(kind=kind,session=signature(d['session']),source=str(d['src']),configs=configs,**extra)
 while len(TRIALS)>20:TRIALS.pop(next(iter(TRIALS)))
 return token

def apply(a,obj,ccd,token):
 d=a.get(obj,ccd);trial=TRIALS.get(token)
 if not trial or trial['source']!=str(d['src']) or trial['session']!=signature(d['session']):raise ValueError('Trial expired or workspace changed; preview again')
 s=copy.deepcopy(d['session'])
 for key,p in trial['configs'].items():
  i=int(key);w,f,e,_=review.inputs(a,obj,ccd,i,p);result=a.fit(w,f,e,p)
  if result['invalid']:raise ValueError('Invalid trial continuum')
  s.setdefault('history',[]).append(dict(time=stamp(),order=i+1,before=copy.deepcopy(s['orders'][i]),after=copy.deepcopy(p),reason=trial['kind']))
  s['orders'][i]=p;s['orders'][i]['accepted']=False
 persist(d,s);TRIALS.pop(token)
 return dict(message=f"{trial['kind']} applied only to the experimental workspace; review required.")

def joint(a,obj,ccd,order,neighbor,p,windows,strength,prior):
 d=a.get(obj,ccd);neighbor=int(neighbor);strength=float(strength);prior=float(prior)
 if neighbor==order or not 0<=neighbor<len(d['w']):raise ValueError('Choose another order')
 if not 0<=strength<=100 or not .001<=prior<=.3:raise ValueError('Invalid coupling/prior')
 windows=[[float(lo),float(hi)] for lo,hi in windows]
 if not 1<=len(windows)<=30 or any(not np.isfinite(x).all() or x[1]<=x[0] for x in windows):raise ValueError('Draw valid shared continuum windows')
 indices=[order,neighbor];cfgs=[a.config(p),a.config(d['session']['orders'][neighbor])];base=[];inputs=[]
 for i,cfg in zip(indices,cfgs):
  cfg['joint']=None;w,f,e,_=review.inputs(a,obj,ccd,i,cfg);q=a.fit(w,f,e,cfg)
  if q['invalid']:raise ValueError(f'Order {i+1} has invalid baseline continuum')
  base.append(q);inputs.append((w,f,e))
 centers=[];values=[];sigmas=[]
 for lo,hi in windows:
  row=[];err=[]
  for side,((w,f,e),q) in enumerate(zip(inputs,base)):
   g=q['good']&~a.interval_mask(w,cfgs[side]['masks'])&(w>=lo)&(w<=hi)&np.isfinite(q['norm'])&(q['norm']>0)
   if g.sum()<5:raise ValueError('Each shared window needs ≥5 usable unmasked pixels in both orders')
   z=np.log(q['norm'][g]);row.append(float(np.median(z)));err.append(max(.002,1.4826*np.median(abs(z-np.median(z)))/np.sqrt(g.sum())))
  centers.append((lo+hi)/2);values.append(row);sigmas.append(err)
 lo=min(x[0] for x in windows);hi=max(x[1] for x in windows);degree=1 if len(windows)>=2 and np.ptp(centers)>0 else 0;k=degree+1;matrix=[];target=[]
 for x,val,err in zip(centers,values,sigmas):
  phi=np.array([1,2*(x-lo)/(hi-lo)-1])[:k]
  for side in (0,1):
   row=np.zeros(2*k);row[side*k:(side+1)*k]=phi/err[side];matrix.append(row);target.append(val[side]/err[side])
  weight=np.sqrt(strength)/np.hypot(*err);matrix.append(np.r_[phi,-phi]*weight);target.append((val[0]-val[1])*weight)
 matrix.extend(np.eye(2*k)/prior);target.extend(np.zeros(2*k));coeff=np.linalg.lstsq(np.array(matrix),np.array(target),rcond=None)[0]
 configs={};series=[]
 for side,(i,cfg,(w,f,e),q) in enumerate(zip(indices,cfgs,inputs,base)):
  correction=dict(coeff=coeff[side*k:(side+1)*k].tolist(),domain=[lo,hi],base_params=model_signature(cfg),base_data=data_signature(w,f,e),windows=windows,strength=strength,prior=prior,neighbor=indices[1-side]+1)
  fac=factor(w,correction)
  if np.nanmax(abs(np.log(fac)))>np.log(1.5):raise ValueError('Correction exceeds factor 1.5: revise baseline continuum/windows')
  cfg['joint']=correction;cfg['accepted']=False;after=a.fit(w,f,e,cfg);configs[str(i)]=cfg
  series.append(dict(order=i+1,w=a.array(w),before=a.array(q['norm']),after=a.array(after['norm']),factor=a.array(fac)))
 token=register(d,'Joint continuum trial',configs,{})
 return dict(token=token,series=series,windows=windows,domain=[lo,hi],note='Shared windows must contain continuum. A smooth log-continuum correction is anchored to each window and softly coupled between orders; it is held constant outside the window range. No line-scale adjustment.')

def line_area(w,norm,lo,hi):
 ids=np.flatnonzero(np.isfinite(w));ids=ids[np.argsort(w[ids])];x=w[ids];dx=np.diff(x);typ=np.median(dx[dx>0]);left=x-np.minimum(np.r_[dx[0],dx],1.5*typ)/2;right=x+np.minimum(np.r_[dx,dx[-1]],1.5*typ)/2
 widths=np.maximum(0,np.minimum(right,hi)-np.maximum(left,lo));valid=np.isfinite(norm[ids]);coverage=widths[valid].sum();area=float(np.sum(widths[valid]*(1-norm[ids][valid])))
 return area,float(coverage)

def sensitivity(a,obj,ccd,order,p,lo,hi,fraction):
 lo,hi,fraction=map(float,(lo,hi,fraction))
 if not np.isfinite([lo,hi,fraction]).all() or hi<=lo or not 0<fraction<=.1:raise ValueError('Invalid line interval or continuum perturbation')
 cfg=a.config(p);w,f,e,_=review.inputs(a,obj,ccd,order,cfg);q=a.fit(w,f,e,cfg);g=np.isfinite(w)&(w>=lo)&(w<=hi)
 if g.sum()<5:raise ValueError('Choose an interval within this order')
 scenarios=[('Current',q['norm'])];errors=[]
 for sign in (-1,1):scenarios.append((f'Continuum {sign*fraction*100:+.1f}%',q['norm']/(1+sign*fraction)))
 if cfg['method']!='manual':
  for key,value in [('low',max(.1,cfg['low']*.7)),('low',min(20,cfg['low']*1.3)),('degree',max(0,cfg['degree']-1)),('degree',min(9,cfg['degree']+1))] if cfg['method']=='polynomial' else [('pieces',max(1,cfg['pieces']-1)),('pieces',min(20,cfg['pieces']+1))]:
   pp=copy.deepcopy(cfg);pp['joint']=None;pp[key]=value
   try:
    rr=a.fit(w,f,e,pp)
    if rr['invalid']:raise ValueError('Invalid continuum')
    scenarios.append((f'{key}={value:g}',rr['norm']))
   except ValueError as exc:errors.append(f'{key}={value}: {exc}')
 rows=[]
 for label,ff in scenarios:
  area,coverage=line_area(w,ff,lo,hi);rows.append(dict(label=label,ew=area,coverage=coverage,flux=a.array(ff[g])))
 return dict(w=a.array(w[g]),scenarios=rows,errors=errors,note='Scenario sensitivity, not a confidence interval. EW is in Å over covered pixel footprints only; gaps are not integrated. Continuum perturbations are user assumptions.')


def scaling(a,obj,ccd,order,p,exposure,exclude,degree,bins):
 import rv_interactive
 d=a.get(obj,ccd);src=rv_interactive.active(a,obj,ccd,review.load(a,obj,ccd));arm=src['arm'];ref=src['rv']['reference_exposure'];degree=int(degree);bins=int(bins)
 if not 0<=degree<=2 or not 6<=bins<=40:raise ValueError('Use degree 0–2 and 6–40 bins')
 exclude=[[float(lo),float(hi)] for lo,hi in exclude]
 if len(exclude)>100 or any(not np.isfinite(x).all() or x[1]<=x[0] for x in exclude):raise ValueError('Invalid scaling exclusions')
 cfg=a.config(p);cfg['joint']=None;con=review.contributions(a,obj,ccd,order,cfg)
 if exposure not in con['names'] or ref not in con['names']:raise ValueError('Exposure/reference not available for this order')
 if exposure==ref:raise ValueError('This is the reference exposure; select a different exposure')
 row=next(x['source_order']-1 for x in con['metadata'] if x['exposure']==exposure);rrow=next(x['source_order']-1 for x in con['metadata'] if x['exposure']==ref)
 q=src['rest'][exposure][arm];qr=src['rest'][ref][arm];w,f,e=q['wave'][row],q['flux'][row],q['err'][row];op,valid=review.linear_operator(qr['wave'][rrow],qr['flux'][rrow],qr['err'][rrow],w);rf=op@np.nan_to_num(qr['flux'][rrow]);re=np.sqrt(op.power(2)@np.nan_to_num(qr['err'][rrow]**2))
 good=valid&np.isfinite(f+e)&(e>0)&(re>0)&(np.divide(f,e,out=np.zeros_like(f),where=e>0)>3)&(np.divide(rf,re,out=np.zeros_like(rf),where=re>0)>3)&~a.interval_mask(w,exclude)
 if good.sum()<80:raise ValueError('Too few positive SNR>3 samples for smooth scaling')
 lo,hi=w[good].min(),w[good].max();xx=[];yy=[]
 for l,h in zip(np.linspace(lo,hi,bins+1)[:-1],np.linspace(lo,hi,bins+1)[1:]):
  g=good&(w>=l)&(w<h)
  if g.sum()>=8:xx.append(float(np.median(w[g])));yy.append(float(np.median(np.log(rf[g]/f[g]))))
 if len(xx)<degree+3:raise ValueError('Too few supported scaling bins')
 xx=np.array(xx);yy=np.array(yy);x=2*(xx-lo)/(hi-lo)-1;keep=np.ones(len(x),bool)
 for _ in range(4):
  coeff=np.polynomial.polynomial.polyfit(x[keep],yy[keep],degree);res=yy-np.polynomial.polynomial.polyval(x,coeff);scatter=max(.01,1.4826*np.median(abs(res[keep]-np.median(res[keep]))));new=abs(res)<3*scatter
  if new.sum()<degree+3 or np.array_equal(new,keep):break
  keep=new
 correction=dict(coeff=coeff.tolist(),domain=[lo,hi],source_order=row+1,reference=ref,base_data=data_signature(w,f,e),exclude=exclude,bins=bins)
 fac=factor(w,correction)
 if np.nanmax(abs(np.log(fac)))>np.log(2):raise ValueError('Additional scaling exceeds factor two: inspect inputs')
 cfg['combination'].setdefault('scale_overrides',{})[exposure]=correction;cfg['combination']['enabled']=True;cfg['accepted']=False
 token=register(d,'Additional exposure scaling trial',{str(order):cfg},{})
 ratio=np.divide(rf,f,out=np.full_like(f,np.nan),where=np.isfinite(f)&(f!=0)&valid)
 return dict(token=token,w=a.array(w),ratio=a.array(ratio),correction=a.array(fac),after=a.array(ratio/fac),bin_w=a.array(xx),bin_ratio=a.array(np.exp(yy)),bin_keep=keep.tolist(),reference=ref,exposure=exposure,source_order=row+1,original_scaling=[x for x in src['scaling'] if x.get('exposure')==exposure and x.get('ccd')==arm and x.get('order')==row+1],note='Reference / exposure AFTER existing handle throughput scaling. Preview adds a smooth residual correction; original scaling is retained. Flux and error receive the same factor. Exclusions affect only this scaling fit.')
