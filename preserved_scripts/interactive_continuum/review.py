"""Experimental review calculations. No production writes; production RVs are immutable; experimental overrides are explicit."""
import copy, json, contextlib, io, warnings
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix, diags
from astropy.io import fits
EXPOSURES={}

def settings(p):
 d=copy.deepcopy(p.get('combination',{}))
 out=dict(enabled=bool(d.get('enabled',False)),low=float(d.get('low',5)),high=float(d.get('high',5)),iterations=int(d.get('iterations',3)),masks={},excluded=list(d.get('excluded',[])),reason=str(d.get('reason',''))[:1000],scale_overrides={})
 if not (.5<=out['low']<=30 and .5<=out['high']<=30 and 0<=out['iterations']<=20):raise ValueError('Invalid exposure rejection controls')
 if len(out['excluded'])>100 or any(not isinstance(x,str) for x in out['excluded']):raise ValueError('Invalid exposure exclusions')
 for exp,intervals in d.get('masks',{}).items():
  if not isinstance(exp,str) or len(intervals)>100:raise ValueError('Invalid exposure masks')
  out['masks'][exp]=[[float(a),float(b)] for a,b in intervals]
  if any(not np.isfinite([a,b]).all() or a>=b for a,b in out['masks'][exp]):raise ValueError('Invalid exposure interval')
 import lab
 for exp,value in d.get('scale_overrides',{}).items():
  if not isinstance(exp,str):raise ValueError('Invalid scaling exposure')
  out['scale_overrides'][exp]=lab.correction_config(value)
 return out

def load(a,obj,ccd):
 key=(obj,ccd)
 if key in EXPOSURES:return EXPOSURES[key]
 import hires_handle_base as h
 from hires_coadd_scaling import scale_to_reference
 d=a.get(obj,ccd);processed=d['src'].parent;cp=processed/'handle_config_used.json';rp=next(processed.glob('*rv_details.json'))
 cfg=json.loads(cp.read_text());rv=json.loads(rp.read_text());arm=f'ccd{ccd}'
 cfg=h.build_config(**cfg);h.apply_runtime_config(cfg)
 with contextlib.redirect_stdout(io.StringIO()):
  tree=h.inspect_makee_tree(Path(cfg['base_path']),cfg['dates'],[arm])
  tree=h.filter_tree_to_allowed_exposures(tree,cfg['allowed_base_exposures'])
  spectra=h.load_all_spectra(tree)
  if not spectra:raise ValueError('No individual exposures found')
  aligned=h.apply_exposure_shifts(spectra,rv['pixel_shifts'],rv['reference_exposure'])
  rest=h.apply_individual_rv_corrections_to_aligned(aligned,rv)
  if cfg.get('coadd_scale_to_reference'):rest,scaling=scale_to_reference(rest,rv['reference_exposure'])
  else:scaling=[]
 sources={str(cp):a.digest(cp),str(rp):a.digest(rp)}
 for dates in tree.values():
  for items in dates.values():
   for info in items.values():
    for product,path in info['files'].items():
     if product in ('Flux','Err','Flat'):sources[str(path)]=a.digest(path)
 previous=d['session'].get('exposure_sources',{})
 if previous and previous!=sources:raise ValueError('Exposure inputs changed since saved review; archive the session before re-review')
 with contextlib.redirect_stdout(io.StringIO()):
  zeros={e:{arm:{'final_shift':0.}} for e in spectra}
  unshifted=h.apply_exposure_shifts(spectra,zeros,rv['reference_exposure'])
 result=dict(rest=rest,aligned=aligned,unshifted=unshifted,config=cfg,rv=rv,arm=arm,sources=sources,scaling=scaling,edge_trim=cfg['edge_trim'])
 EXPOSURES[key]=result
 return result

def linear_operator(w,f,e,dest):
 # Adjacent native samples only. No interpolation across masked samples or gaps.
 ids=np.flatnonzero(np.isfinite(w));ids=ids[np.argsort(w[ids])];x=w[ids]
 if len(x)<2 or np.any(np.diff(x)<=0):raise ValueError('Invalid exposure wavelength grid')
 j=np.searchsorted(x,dest);left=np.clip(j-1,0,len(x)-2);right=left+1
 t=(dest-x[left])/(x[right]-x[left]);valid=np.isfinite(dest)&(t>=0)&(t<=1)&(x[right]-x[left]<1.5*np.median(np.diff(x)))
 l,r=ids[left],ids[right]
 # Exact endpoint samples do not depend on an invalid zero-weight neighbor.
 valid&=((t==1)|(np.isfinite(f[l]+e[l])&(e[l]>0)))&((t==0)|(np.isfinite(f[r]+e[r])&(e[r]>0)))
 rows=np.flatnonzero(valid);weights=np.r_[1-t[rows],t[rows]];cols=np.r_[l[rows],r[rows]];rr=np.tile(rows,2);nonzero=weights>0
 return csr_matrix((weights[nonzero],(rr[nonzero],cols[nonzero])),shape=(len(dest),len(w))),valid

def reject(flux,var,good,low,high,iterations):
 keep=good.copy()
 with warnings.catch_warnings():
  warnings.simplefilter('ignore',RuntimeWarning)
  for _ in range(iterations):
   values=np.where(keep,flux,np.nan);center=np.nanmedian(values,axis=0);scatter=1.4826*np.nanmedian(abs(values-center),axis=0)
   scale=np.maximum(np.sqrt(var),scatter[None,:]);z=np.divide(flux-center,scale,out=np.zeros_like(flux),where=scale>0)
   bad=keep&((z < -low)|(z > high))&(keep.sum(0)>=3)
   # Keep at least two measurements; reject the strongest discrepancy first.
   worst=np.argmax(np.where(bad,abs(z),-1),axis=0);cols=np.flatnonzero(bad.any(0))
   if not len(cols):break
   keep[worst[cols],cols]=False
 return keep

def contributions(a,obj,ccd,order,p):
 import rv_interactive
 d=a.get(obj,ccd);src=rv_interactive.active(a,obj,ccd,load(a,obj,ccd));w=d['w'][order];cfg=settings(p);rows=[];covs=[];names=[];metadata=[];masks=[]
 finite=w[np.isfinite(w)];lo,hi=finite.min(),finite.max()
 for name,arms in src['rest'].items():
  if src['arm'] not in arms:continue
  q=arms[src['arm']];overlaps=[]
  for x in q['wave']:
   v=x[np.isfinite(x)];overlaps.append(max(0,min(hi,v.max())-max(lo,v.min())) if len(v) else 0)
  i=int(np.argmax(overlaps))
  if overlaps[i]<.5*(hi-lo):continue
  sw=q['wave'][i];sf=q['flux'][i];se=q['err'][i]
  correction=cfg['scale_overrides'].get(name)
  if correction:
   import lab
   if correction['base_data']!=lab.data_signature(sw,sf,se) or correction['source_order']!=i+1:raise ValueError('Scaling correction is stale; preview it again')
   fac=lab.factor(sw,correction);sf=sf*fac;se=se*fac
  op,valid=linear_operator(sw,sf,se,w);ff=np.asarray(op@np.nan_to_num(sf));cv=(op@diags(np.where(np.isfinite(se),se**2,0))@op.T).tocsr();vv=cv.diagonal();ff[~valid]=np.nan;vv[~valid]=np.nan
  user=a.interval_mask(w,cfg['masks'].get(name,[]))
  if name in cfg['excluded']:user[:]=True
  # Preserve the reviewed coadd footprint and existing edge policy.
  valid&=np.isfinite(d['f'][order]+d['e'][order])&(d['e'][order]>0)
  ff[~valid]=np.nan;vv[~valid]=np.nan
  rows.append((ff,vv));covs.append(cv);names.append(name);masks.append(user)
  rec=src['rv']['exposures'].get(name,{}).get(src['arm'],{})
  metadata.append(dict(exposure=name,source_order=i+1,pixel_shift=q.get('applied_shift',0),**rec))
 if not rows:raise ValueError('No matching exposure orders')
 unknown=(set(cfg['masks'])|set(cfg['excluded'])|set(cfg['scale_overrides']))-set(names)
 if unknown:raise ValueError('Unknown exposure for this order: '+str(sorted(unknown)))
 f=np.array([r[0] for r in rows]);v=np.array([r[1] for r in rows]);masked=np.array(masks);good=np.isfinite(f+v)&(v>0)&~masked
 keep=reject(f,v,good,cfg['low'],cfg['high'],cfg['iterations'])
 iv=np.divide(1,v,out=np.zeros_like(v),where=keep);den=iv.sum(0);alpha=np.divide(iv,den,out=np.zeros_like(iv),where=den>0)
 flux=(np.nan_to_num(f)*alpha).sum(0);flux[den<=0]=np.nan
 cv=sum((diags(al)@c@diags(al) for al,c in zip(alpha,covs)));err=np.sqrt(cv.diagonal());err[den<=0]=np.nan
 return dict(w=w,flux=flux,err=err,cov=cv,individual=f,var=v,weights=alpha,keep=keep,rejected=good&~keep,masked=masked,names=names,metadata=metadata,sources=src['sources'],scaling=src['scaling'],count=keep.sum(0))

def inputs(a,obj,ccd,order,p):
 d=a.get(obj,ccd)
 if not settings(p)['enabled'] and not d['session'].get('rv_overrides'):return d['w'][order],d['f'][order],d['e'][order],None
 r=contributions(a,obj,ccd,order,p)
 return r['w'],r['flux'],r['err'],r

def exposure_payload(a,obj,ccd,order,p):
 r=contributions(a,obj,ccd,order,p);d=a.get(obj,ccd);src=load(a,obj,ccd)
 regions=src['rv'].get('regions',{}).get(src['arm'],[]);region=regions[0] if regions else None
 match=int(np.argmax([np.sum((row>=region[0])&(row<=region[1])) for row in d['w']])) if region else None
 return dict(rv_region=region,rv_order=match,loa_vrad=src['rv'].get('loa_vrad'),w=a.array(r['w']),baseline=a.array(d['f'][order]),combined=a.array(r['flux']),error=a.array(r['err']),count=r['count'].tolist(),exposures=[dict(**meta,flux=a.array(f),error=a.array(np.sqrt(v)),weight=a.array(weight),rejected=rej.tolist(),masked=mask.tolist()) for meta,f,v,weight,rej,mask in zip(r['metadata'],r['individual'],r['var'],r['weights'],r['rejected'],r['masked'])],note='Saved pixel shifts and CCD RVs; throughput scaling reconstructed with handle routine. Preview uses adjacent-sample linear resampling with propagated covariance. Rejection requires at least three valid exposures. Recombination changes the fit/export only when enabled.')

def merged(a,obj,ccd,override=None):
 d=a.get(obj,ccd);ids=[];fits_=[];raw=[];recombined=[];errors=[]
 for i,saved in enumerate(d['session']['orders']):
  p=override[1] if override and i==override[0] else saved
  if not p['included']:continue
  try:
   w,f,e,r=inputs(a,obj,ccd,i,p);q=a.fit(w,f,e,p)
   if q['invalid']:raise ValueError('Non-positive continuum')
   ids.append(i);fits_.append(q);raw.append(f);recombined.append(r)
  except ValueError as exc:errors.append(dict(order=i+1,error=str(exc)))
 if not ids:raise ValueError('No valid included orders')
 n=dict(header=d['header'],wave=d['w'][ids],flux=np.array([q['norm'] for q in fits_]),err=np.array([q['error'] for q in fits_]),continuum=np.array([q['continuum'] for q in fits_]),raw_flux=np.array(raw),keep=np.isin(np.arange(len(d['w'])),ids),flags=np.array([q['outside'] for q in fits_],dtype='uint16')*2,experimental=d['experimental'][ids])
 r,data=a.fm.merge(n)
 # Recompute weights with the propagated marginal variances, then carry the
 # full covariance through the same weights. Continuum uncertainty is unknown.
 for j,con in enumerate(recombined):
  if con is None:continue
  c=fits_[j]['continuum'];inv=np.divide(1,c,out=np.zeros_like(c),where=np.isfinite(c)&(c>0));cn=diags(inv)@con['cov']@diags(inv);op=data['operators'][j];new=(op@cn@op.T).tocsr()
  data['covariance'][j]=new;data['var'][j]=new.diagonal()
  data['var'][j,data['coverage'][j]<=1e-8]=np.nan
 step=r['step'];r=a.fm.combine(data);r.update(grid=data['grid'],step=step)

 return n,r,data,ids,errors,recombined

def overview(a,obj,ccd,order,p):
 n,r,data,ids,errors,_=merged(a,obj,ccd,(order,p));d=a.get(obj,ccd)
 result=dict(w=a.array(r['wave']),flux=a.array(r['flux']),error=a.array(r['err']),count=r['norder'].tolist(),errors=errors,orders=ids,reviewed=sum(x['accepted'] for x in d['session']['orders']))
 source=d['src'].with_name(d['src'].name.replace('coadd','final'))
 if source.exists():
  with fits.open(source) as h:
   t=h['SPECTRUM'].data if 'SPECTRUM' in h else h[1].data
   result['baseline']=dict(w=a.array(t['WAVE']),flux=a.array(t['FLUX']))
 overlaps=[]
 if order in ids:
  k=ids.index(order)
  for j,other in enumerate(ids):
   if j==k:continue
   sel=(r['alpha'][k]>0)&(r['alpha'][j]>0)
   if not sel.any():continue
   x=data['flux'][k,sel];y=data['flux'][j,sel];ex=np.sqrt(data['var'][k,sel]);ey=np.sqrt(data['var'][j,sel]);z=(x-y)/np.sqrt(ex**2+ey**2)
   overlaps.append(dict(order=other+1,w=a.array(r['wave'][sel]),first=a.array(x),second=a.array(y),first_error=a.array(ex),second_error=a.array(ey),merged=a.array(r['flux'][sel]),merged_error=a.array(r['err'][sel]),first_weight=a.array(r['alpha'][k,sel]),second_weight=a.array(r['alpha'][j,sel]),difference_sigma=a.array(z),count=r['norder'][sel].tolist(),median_difference=float(np.median(x-y)),rms_sigma=float(np.sqrt(np.mean(z*z))),median_precision_gain=float(np.median(np.minimum(ex,ey)/r['err'][sel]))))
 result['overlaps']=overlaps
 return result
