"""Interactive native-pixel CCF trials and explicit experimental RV adoption.

Template wavelengths follow the existing handle convention: rest-frame air Å.
Windows refer to the approximate rest frame at the saved RV, not observer frame.
"""
import copy,datetime,json,uuid
from pathlib import Path
import numpy as np
from scipy.signal import find_peaks
from scipy.optimize import minimize_scalar,brentq
import review
C=299792.458
TRIALS={}
ACTIVE={}

def validate(p):
 windows={}
 for key in ('windows','exclude'):
  vals=[[float(a),float(b)] for a,b in p.get(key,[])]
  if len(vals)>30 or any(not np.isfinite([a,b]).all() or not 3000<=a<b<=11000 for a,b in vals):raise ValueError('Invalid RV '+key)
  windows[key]=vals
 if not windows['windows']:raise ValueError('Draw at least one CCF window')
 vmin,vmax,step=[float(p.get(k,d)) for k,d in [('vmin',-500),('vmax',500),('step',1)]]
 degree=int(p.get('degree',1));snr_cap=float(p.get('snr_cap',100))
 if not np.isfinite(snr_cap) or not 20<=snr_cap<=1000:raise ValueError('CCF SNR cap must be between 20 and 1000')
 if not np.isfinite([vmin,vmax,step]).all() or not (-1500<=vmin<vmax<=1500 and .1<=step<=10 and (vmax-vmin)/step<=6000 and 0<=degree<=2):raise ValueError('Invalid velocity search or local continuum degree')
 return dict(**windows,vmin=vmin,vmax=vmax,step=step,degree=degree,snr_cap=snr_cap,pixel_ccf=bool(p.get('pixel_ccf',True)))

def local_continuum(w,f,e,degree):
 good=np.isfinite(w+f+e)&(e>0)
 if good.sum()<max(15,degree+5):raise ValueError('Too few local continuum points')
 x=(w-np.mean(w[good]))/max(np.ptp(w[good]),1e-8);keep=good.copy()
 for _ in range(5):
  coef=np.polynomial.polynomial.polyfit(x[keep],f[keep],degree,w=1/e[keep]);cont=np.polynomial.polynomial.polyval(x,coef)
  z=(f-cont)/e;center=np.median(z[keep]);sigma=max(1.,1.4826*np.median(abs(z[keep]-center)));new=keep&(z>center-2*sigma)&(z<center+3*sigma)
  if new.sum()<max(15,degree+5) or np.array_equal(keep,new):break
  keep=new
 if np.any(~np.isfinite(cont[good])|(cont[good]<=0)):raise ValueError('Non-positive local continuum: change windows/degree')
 return cont

def templates(a,src):
 import hires_handle_base as h
 result={}
 for role,preset,dirkey in [('primary','rv_template_preset','rv_template_dir'),('secondary','rv_secondary_template_preset','rv_secondary_template_dir')]:
  try:
   name,folder,files=h.resolve_template_spec(src['config'],preset,dirkey);path=Path(folder)/files[src['arm']];w,f=h.load_ascii_template(path)
   ix=np.argsort(w);w,f=w[ix],f[ix];good=np.isfinite(w+f);w,f=w[good],f[good]
   if len(w)<30 or np.any(np.diff(w)<=0):raise ValueError('Invalid template wavelength grid')
   result[role]=dict(name=name,path=str(path),sha256=a.digest(path),w=w,f=f)
  except (ValueError,OSError) as exc:result[role]=dict(error=str(exc))
 return result

def selected_alignment(src,exposure,pixel):
 if exposure not in src['aligned'] or src['arm'] not in src['aligned'][exposure]:raise ValueError('Exposure lacks this CCD/alignment')
 return (src['aligned'] if pixel else src['unshifted'])[exposure][src['arm']]

def base_velocity(src,exposure):
 v=src['rv']['exposures'].get(exposure,{}).get(src['arm'],{}).get('chosen_rv')
 if v is None or not np.isfinite(v):v=src['rv'].get('loa_vrad')
 return float(v) if v is not None and np.isfinite(v) else 0.

def overview(a,obj,ccd,exposure=None,pixel=True):
 import hires_handle_base as h
 src=review.load(a,obj,ccd);names=sorted(e for e,x in src['aligned'].items() if src['arm'] in x)
 if not names:raise ValueError('No usable individual exposures')
 exposure=exposure or names[0];q=selected_alignment(src,exposure,pixel);base=base_velocity(src,exposure);parts=[]
 for w,f,e in zip(q['wave'],q['flux'],q['err']):
  x=h.vacuum_to_air(w/(1+base/C));g=np.isfinite(x+f+e)&(e>0)
  if g.sum()<20:continue
  try:c=local_continuum(x[g],f[g],e[g],1)
  except ValueError:continue
  # This display decimation is not used in the CCF calculation.
  ids=np.flatnonzero(g)[::4];c=np.interp(x[ids],x[g],c)
  parts.append(dict(w=a.array(x[ids]),flux=a.array(f[ids]/c)))
 t=templates(a,src);summ={k:({x:v[x] for x in ('name','path','sha256')}|dict(min=float(v['w'].min()),max=float(v['w'].max()))) if 'error' not in v else v for k,v in t.items()}
 defaults=src['rv'].get('regions',{}).get(src['arm'],[])
 if ccd==1 and obj=='9103':defaults=[[3925,3975]]
 elif ccd==2:defaults=[[5160,5195]]
 elif ccd==3:defaults=[[6540,6585]]
 d=a.get(obj,ccd)
 return dict(exposure=exposure,exposures=names,parts=parts,base_rv=base,windows=defaults,templates=summ,loa=src['rv'].get('loa_vrad'),adopted=d['session'].get('rv_overrides',{}),revision=d['session'].get('rv_revision',0),pixel_ccf=pixel)

def prepare(a,q,base,p,tpls):
 import hires_handle_base as h
 segments=[];used=np.zeros_like(q['wave'],bool);warnings=[]
 # Merge overlapping windows first: a pixel must not receive extra weight twice.
 intervals=[]
 for lo,hi in sorted(p['windows']):
  if intervals and lo<=intervals[-1][1]:intervals[-1][1]=max(hi,intervals[-1][1])
  else:intervals.append([lo,hi])
 for lo,hi in intervals:
  for order,(w,f,e) in enumerate(zip(q['wave'],q['flux'],q['err'])):
   x=h.vacuum_to_air(w/(1+base/C));g=np.isfinite(x+f+e)&(e>0)&(x>=lo)&(x<=hi)&~a.interval_mask(x,p['exclude'])
   if g.sum()<20:continue
   ids=np.flatnonzero(g);wv=w[ids];xx=x[ids];ff=f[ids];ee=e[ids]
   try:c=local_continuum(xx,ff,ee,p['degree'])
   except ValueError as exc:warnings.append(f'Order {order+1}: {exc}');continue
   restlo=h.vacuum_to_air(wv/(1+p['vmax']/C));resthi=h.vacuum_to_air(wv/(1+p['vmin']/C));common=np.ones(len(wv),bool);prepared={}
   for role,t in tpls.items():
    if 'error' in t:continue
    tw,tf=t['w'],t['f'];sel=(tw>=restlo.min()-2)&(tw<=resthi.max()+2)
    if sel.sum()<20:common[:]=False;continue
    tx=tw[sel];ty=tf[sel]
    try:tc=local_continuum(tx,ty,np.ones_like(ty)*max(np.std(ty)*.1,1e-4),p['degree'])
    except ValueError as exc:raise ValueError(f'{role} template continuum: {exc}') from exc
    prepared[role]=(tx,ty/tc)
    common&=(restlo>=tx[0])&(resthi<=tx[-1])
    # Require support for every tested velocity; never span template gaps.
    gaps=np.flatnonzero(np.diff(tx)>5*np.median(np.diff(tx)))
    for j in gaps:common&=~((restlo<tx[j+1])&(resthi>tx[j]))
   if common.sum()<20:continue
   segments.append(dict(w=wv[common],x=xx[common],f=ff[common]/c[common],e=np.maximum(ee[common]/c[common],1/p['snr_cap']),templates=prepared,order=order+1))
 if not segments:raise ValueError('No common supported pixels in selected windows. Check coverage, templates and velocity limits.')
 return segments,warnings

def measure_segments(segments,role,velocities):
 import hires_handle_base as h
 waves=np.concatenate([s['w'] for s in segments]);flux=np.concatenate([s['f'] for s in segments]);err=np.concatenate([s['e'] for s in segments]);iv=1/err**2
 groups=np.concatenate([np.full(len(s['w']),j,int) for j,s in enumerate(segments)]);den=np.bincount(groups,weights=iv)
 y=flux-(np.bincount(groups,weights=iv*flux)/den)[groups];yy=float(np.dot(iv,y*y))
 if yy<=1e-12:raise ValueError('Observed spectrum has no usable line contrast')
 def evaluate(v):
  vals=[]
  for s in segments:
   tw,tf=s['templates'][role];vals.append(np.interp(h.vacuum_to_air(s['w']/(1+v/C)),tw,tf))
  t=np.concatenate(vals);t-=(np.bincount(groups,weights=iv*t)/den)[groups]
  tt=float(np.dot(iv,t*t));cross=float(np.dot(iv,y*t));r=cross/np.sqrt(yy*tt) if tt>1e-12 else 0
  return r,yy-max(0,cross)**2/tt if tt>1e-12 else yy
 values=np.array([evaluate(v) for v in velocities]);corr,chi2=values.T;k=int(np.argmax(corr));rv=float(velocities[k]);flags=[]
 if k in (0,len(velocities)-1):flags.append('peak_at_search_boundary')
 elif corr[k]>0:
  opt=minimize_scalar(lambda v:evaluate(v)[1],bounds=(velocities[k-1],velocities[k+1]),method='bounded',options={'xatol':1e-5})
  if opt.success:rv=float(opt.x)
 best_corr,best_chi2=evaluate(rv);improvement=yy-best_chi2
 if best_corr<=0 or improvement<9:flags.append('weak_line_detection')
 def crossing(direction):
  candidates=velocities[velocities<rv][::-1] if direction<0 else velocities[velocities>rv]
  last=rv
  for v in candidates:
   if evaluate(v)[1]>=best_chi2+1:
    return float(brentq(lambda x:evaluate(x)[1]-best_chi2-1,min(last,v),max(last,v),xtol=1e-5))
   last=v
  return None
 left,right=crossing(-1),crossing(1);unc=(right-left)/2 if left is not None and right is not None else None
 if unc is None:flags.append('unbounded_formal_interval')
 peaks,_=find_peaks(corr);other=[int(j) for j in peaks if abs(velocities[j]-rv)>max(10,3*(unc or 0))];other=sorted(other,key=lambda j:corr[j],reverse=True)
 if other and chi2[other[0]]-best_chi2<9:flags.append('competing_peak')
 aligned=[]
 for s in segments:
  tw,tf=s['templates'][role];aligned.append(np.interp(h.vacuum_to_air(s['w']/(1+rv/C)),tw,tf))
 return dict(rv=rv,formal_error=unc,interval=[left,right],peak=float(best_corr),delta_chi2=float(improvement),flags=flags,npix=len(waves),ccf=corr.tolist(),chi2=chi2.tolist(),secondary_peaks=[dict(rv=float(velocities[j]),ccf=float(corr[j]),delta_chi2=float(chi2[j]-best_chi2)) for j in other[:3]],model=np.concatenate(aligned).tolist())

def calculate(a,obj,ccd,exposure,p):
 p=validate(p);src=review.load(a,obj,ccd);q=selected_alignment(src,exposure,p['pixel_ccf']);base=base_velocity(src,exposure);tpls=templates(a,src)
 failure=None
 try:
  if all('error' in t for t in tpls.values()):raise ValueError('Neither template is available')
  segments,warnings=prepare(a,q,base,p,tpls)
 except ValueError as exc:
  segments=[];failure=str(exc);warnings=[failure]
  single={}
  for role,t in tpls.items():
   if 'error' in t:continue
   try:single[role]=prepare(a,q,base,p,{role:t})
   except ValueError:pass
  if len(single)==1:
   role,(segments,notes)=next(iter(single.items()));failure=None;warnings=notes+['Only one template has usable coverage/continuum; no independent template confirmation.']
   for other in tpls:
    if other!=role:tpls[other]=dict(tpls[other],error='No usable template support for these windows/search limits')
 vel=np.linspace(p['vmin'],p['vmax'],int(np.ceil((p['vmax']-p['vmin'])/p['step']))+1);results={}
 sources=dict(src['sources']);sources[str(Path(__file__).resolve())]=a.digest(Path(__file__))
 for role,t in tpls.items():
  if 'error' in t:results[role]=dict(error=t['error']);continue
  sources[t['path']]=t['sha256']
  if failure:results[role]=dict(error=failure,name=t['name']);continue
  try:results[role]=dict(measure_segments(segments,role,vel),name=t['name'],path=t['path'],sha256=t['sha256'])
  except (ValueError,KeyError) as exc:results[role]=dict(error=str(exc),name=t['name'])
 usable=[r for r in results.values() if 'rv' in r];difference=abs(usable[0]['rv']-usable[1]['rv']) if len(usable)==2 else None
 if difference is not None:
  tol=max(3.,3*np.hypot(*[r['formal_error'] or 0 for r in usable]))
  if difference>tol:warnings.append(f'Templates disagree by {difference:.2f} km/s (comparison threshold {tol:.2f}); inspect lines and LOA.')
 token=uuid.uuid4().hex;d=a.get(obj,ccd)
 result=dict(token=token,object=obj,ccd=ccd,exposure=exposure,settings=p,base_rv=base,velocity=vel.tolist(),results=results,template_difference=difference,warnings=warnings,w=a.array(np.concatenate([s['x'] for s in segments]) if segments else []),flux=a.array(np.concatenate([s['f'] for s in segments]) if segments else []),segment_lengths=[len(s['w']) for s in segments],source_orders=[s['order'] for s in segments],loa=src['rv'].get('loa_vrad'),sources=sources,revision=d['session'].get('rv_revision',0),time=datetime.datetime.now(datetime.timezone.utc).isoformat(),algorithm='native_weighted_ccf_v1',note='Formal interval is conditional Δχ²=1 with fitted line amplitude/segment offsets and the selected SNR weighting cap; it excludes template, continuum and wavelength-calibration systematics. Saved pixel alignment is optional; no new pixel CCF is measured.')
 TRIALS[token]=result
 while len(TRIALS)>32:TRIALS.pop(next(iter(TRIALS)))
 return result

def active(a,obj,ccd,src,overrides=None):
 overrides=a.get(obj,ccd)['session'].get('rv_overrides',{}) if overrides is None else overrides
 if not overrides:return src
 key=(obj,ccd,json.dumps(overrides,sort_keys=True))
 if key in ACTIVE:return ACTIVE[key]
 import hires_handle_base as h
 from hires_coadd_scaling import scale_to_reference
 aligned=copy.deepcopy(src['aligned']);rv=copy.deepcopy(src['rv']);sources=dict(src['sources'])
 for exposure,record in overrides.items():
  aligned[exposure][src['arm']]=copy.deepcopy(selected_alignment(src,exposure,record['pixel_ccf']))
  rv['exposures'][exposure][src['arm']].update(chosen_rv=record['rv'],chosen_source='interactive_'+record['choice'],decision='interactive: '+record['reason'])
  sources.update(record.get('sources',{}))
 rest=h.apply_individual_rv_corrections_to_aligned(aligned,rv)
 if src['config'].get('coadd_scale_to_reference'):rest,scaling=scale_to_reference(rest,rv['reference_exposure'])
 else:scaling=[]
 result=dict(src,rest=rest,rv=rv,sources=sources,scaling=scaling)
 ACTIVE[key]=result
 while len(ACTIVE)>6:ACTIVE.pop(next(iter(ACTIVE)))
 return result

def persist(a,d,session):
 tmp=d['path'].with_suffix('.tmp');tmp.write_text(json.dumps(session,indent=2));tmp.replace(d['path']);d['session']=session

def adopt(a,obj,ccd,token,choice,reason):
 reason=str(reason).strip()
 if not reason:raise ValueError('Record a reason for the adopted RV')
 trial=TRIALS.get(token)
 if not trial or trial['object']!=obj or trial['ccd']!=ccd:raise ValueError('Trial expired or wrong object/CCD; calculate again')
 d=a.get(obj,ccd);src=review.load(a,obj,ccd)
 if trial['revision']!=d['session'].get('rv_revision',0):raise ValueError('CCD RV state changed; calculate again')
 sources=dict(trial['sources']);exp=trial['exposure'];flags=[]
 if choice in ('primary','secondary'):
  result=trial['results'][choice]
  if 'rv' not in result:raise ValueError('Selected template did not yield an RV')
  value=result['rv'];flags=result['flags']
 elif choice=='blue':
  if ccd==1:raise ValueError('Blue cannot donate to itself')
  blue=review.load(a,obj,1);bd=a.get(obj,1);record=bd['session'].get('rv_overrides',{}).get(exp)
  value=record['rv'] if record else blue['rv']['exposures'].get(exp,{}).get('ccd1',{}).get('chosen_rv')
  if value is None or not np.isfinite(value):raise ValueError('No accepted blue RV for this exposure')
  # Donation to a different pixel alignment is not generally a valid correction.
  target_shift=selected_alignment(src,exp,trial['settings']['pixel_ccf']).get('applied_shift',0)
  if not trial['settings']['pixel_ccf'] and target_shift!=src['aligned'][exp][src['arm']].get('applied_shift',0):raise ValueError('Restore saved pixel alignment before donating the saved blue RV')
  sources.update(blue['sources'])
  if record:sources.update(record.get('sources',{}))
 else:raise ValueError('Choose primary, secondary or same-exposure blue')
 for path,sha in sources.items():
  if a.digest(Path(path))!=sha:raise ValueError('Input changed: '+path)
 session=copy.deepcopy(d['session']);before=copy.deepcopy(session.get('rv_overrides',{}));record=dict(rv=float(value),choice=choice,reason=reason[:1000],pixel_ccf=trial['settings']['pixel_ccf'],flags=flags,trial=token,sources=sources,templates={k:{field:v.get(field) for field in ('rv','formal_error','flags','error')} for k,v in trial['results'].items()})
 session.setdefault('rv_overrides',{})[exp]=record
 active(a,obj,ccd,src,session['rv_overrides']) # Validate all inputs before persisting.
 folder=d['out']/'rv_trials';folder.mkdir(exist_ok=True);path=folder/(token+'.json');path.write_text(json.dumps(trial,indent=2));record['trial_file']=str(path);record['sources'][str(path)]=a.digest(path)
 session.setdefault('rv_history',[]).append(dict(time=trial['time'],exposure=exp,before=before,after=copy.deepcopy(session['rv_overrides']),reason=reason))
 for cfg in session['orders']:cfg.setdefault('combination',{})['enabled']=True;cfg['combination'].pop('scale_overrides',None);cfg['joint']=None;cfg['accepted']=False
 session['rv_revision']=session.get('rv_revision',0)+1;session['version']=5
 persist(a,d,session)
 return dict(rv=value,exposure=exp,invalidated_orders=len(session['orders']),flags=flags,message='Experimental RV adopted for this exposure/CCD. Entire CCD recombination enabled; all continuum reviews invalidated.')

def restore(a,obj,ccd,exposure):
 d=a.get(obj,ccd);session=copy.deepcopy(d['session']);before=copy.deepcopy(session.get('rv_overrides',{}))
 if exposure not in before:raise ValueError('No interactive RV to restore for this exposure')
 session['rv_overrides'].pop(exposure)
 session.setdefault('rv_history',[]).append(dict(time=datetime.datetime.now(datetime.timezone.utc).isoformat(),exposure=exposure,before=before,after=copy.deepcopy(session['rv_overrides']),reason='Restore production RV and pixel alignment'))
 for cfg in session['orders']:cfg['accepted']=False;cfg['joint']=None;cfg.get('combination',{}).pop('scale_overrides',None)
 session['rv_revision']=session.get('rv_revision',0)+1;persist(a,d,session)
 return dict(message='Saved RV restored; recombination remains enabled and continuum review is required.')


def export_metadata(a,obj,ccd,header):
 from astropy.io import fits
 d=a.get(obj,ccd);src=active(a,obj,ccd,review.load(a,obj,ccd));records=[]
 for exp,arms in src['rest'].items():
  if src['arm'] not in arms:continue
  info=src['rv']['exposures'][exp][src['arm']];override=d['session']['rv_overrides'].get(exp,{})
  records.append(dict(exposure=exp,rv=info['chosen_rv'],pixel_shift=arms[src['arm']].get('applied_shift',0),source=info.get('chosen_source','saved'),primary=override.get('templates',{}).get('primary',{}).get('rv',info.get('primary_rv')),secondary=override.get('templates',{}).get('secondary',{}).get('rv',info.get('secondary_rv'))))
 for key in list(header):
  if key.startswith('RV'):del header[key]
 header['RV_MODE']='INTERACTIVE';header['RVSTRAT']='PER_EXPOSURE_CCD';header['RV_UNIT']='km/s';header['RVRPT']='rv_strategy.json';header['RVNEXP']=len(records)
 header[f'RV_CCD{ccd}']=(float(np.median([r['rv'] for r in records])),'Median input RV; individual values in RV_APPLIED')
 cols=[]
 for name,key,fmt in [('EXPOSURE','exposure','64A'),('RV','rv','D'),('PIXSHIFT','pixel_shift','D'),('SOURCE','source','64A'),('PRIMARY','primary','D'),('SECONDARY','secondary','D')]:
  values=[r[key] if r[key] is not None else np.nan for r in records];cols.append(fits.Column(name=name,format=fmt,array=values))
 return fits.BinTableHDU.from_columns(cols,name='RV_APPLIED'),dict(ccd=ccd,exposures=records,overrides=d['session']['rv_overrides'],history=d['session'].get('rv_history',[]))
