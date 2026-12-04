"""Local LTE abundance profiles, with continuum and wavelength nuisance parameters.
Saves detections, limits, and failed/contaminated fits separately; never edits input FITS.
"""
from pathlib import Path
import os,json,csv,sys
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares
from scipy.interpolate import interp1d
from concurrent.futures import ProcessPoolExecutor
from astropy.io import fits
from synthesis import p,synple
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
SOURCE=Path(json.loads((p/'analysis_config.json').read_text())['source'])
FEATURES={
 'Li':(3,[6707.8]),'C':(6,[4297.,4312.,4323.]),'O':(8,[6300.304,7771.944,7774.166,7775.388]),
 'Na':(11,[5682.633,5688.205,5889.951,5895.924]),'Mg':(12,[4571.096,4702.991,5172.684,5183.604,5528.405,5711.088]),
 'Al':(13,[3944.006,3961.520]),'Si':(14,[3905.523,4102.936,5684.484,5701.104]),'K':(19,[7698.965]),
 'Ca':(20,[4226.728,4425.437,4434.957,4454.779,5588.749,6122.217,6162.173,6439.075]),
 'Sc':(21,[4246.822,4314.083,4400.389,5526.790]),'Ti':(22,[3759.291,3761.321,4395.031,4443.801,4468.507,4533.240,4981.731,4991.067]),
 'V':(23,[4379.230,4389.980,5727.05]),'Cr':(24,[4254.332,4274.797,4289.717,5206.037,5208.425]),
 'Mn':(25,[4030.753,4033.062,4034.483,4754.042,4823.524]),'Co':(27,[3845.467,3995.306,4110.530,4121.311]),
 'Ni':(28,[3807.140,3858.292,4401.538,5476.900,6643.630,6767.772]),'Cu':(29,[5105.541,5782.132]),'Zn':(30,[4722.153,4810.528]),
 'Sr':(38,[4077.709,4215.519]),'Y':(39,[3774.331,3950.352,4398.013,4883.684,5087.416,5200.406]),
 'Zr':(40,[4208.980,4317.321,5112.270]),'Ba':(56,[4554.029,4934.076,5853.668,6141.713,6496.897]),
 'La':(57,[3988.515,4086.709,4123.225,4333.753]),'Ce':(58,[4073.474,4562.359,4628.160]),
 'Nd':(60,[4061.080,4109.448,4446.380,5319.815]),'Eu':(63,[4129.725,4205.042,6645.064])}

def read_arms():
 arms=[]
 for fp in sorted(SOURCE.glob('*final_ccd*.fits')):
  with fits.open(fp) as h:
   d=h[1].data;q=np.isfinite(d['WAVE']+d['FLUX']+d['ERR'])&(d['ERR']>0)
   if 'MASK' in d.names:q&=d['MASK']==0
   arms.append((np.array(d['WAVE'][q]),np.array(d['FLUX'][q]),np.array(d['ERR'][q])))
 return arms

def worker(task):
 model,xi,element,z,center,half,offset,base_abu=task
 out=p/'element_synthesis'/element/f'{center:.3f}'/f'd{offset:+.2f}';out.mkdir(parents=True,exist_ok=True);target=out/'spectrum.npz'
 if target.exists():return str(target)
 abu=np.array(base_abu);abu[z-1]*=10**offset
 os.chdir(out);s=synple.syn(model,(center-half-2,center+half+2),dw=.006,vmicro=xi,abu=abu,linelist=[str(p/'background_hfs.11')]+list(synple.linelist0[1:]))
 w,f,c=s[:3];np.savez(target,wave=w,flux=f,continuum=c,AX=np.log10(abu[z-1])+12)
 return str(target)

def group_worker(task):
 model,xi,element,z,windows,offset,base_abu=task
 destinations=[p/'element_synthesis'/element/f'{c:.3f}'/f'd{offset:+.2f}'/'spectrum.npz' for c,h in windows]
 if all(path.exists() for path in destinations):return element
 out=p/'element_synthesis'/element/'shared_grid'/f'd{offset:+.2f}';out.mkdir(parents=True,exist_ok=True);target=out/'spectrum.npz'
 if target.exists():
  cached=np.load(target);w,f,c=cached['wave'],cached['flux'],cached['continuum'];ax=float(cached['AX'])
 else:
  abu=np.array(base_abu);abu[z-1]*=10**offset;os.chdir(out)
  lo=min(c-h-2 for c,h in windows);hi=max(c+h+2 for c,h in windows)
  result=synple.syn(model,(lo,hi),dw=.006,vmicro=xi,abu=abu,linelist=[str(p/'background_hfs.11')]+list(synple.linelist0[1:]))
  w,f,c=result[:3];ax=np.log10(abu[z-1])+12;np.savez(target,wave=w,flux=f,continuum=c,AX=ax)
 for (center,half),path in zip(windows,destinations):
  if path.exists():continue
  q=abs(w-center)<half+2;path.parent.mkdir(parents=True,exist_ok=True);np.savez(path,wave=w[q],flux=f[q],continuum=c[q],AX=ax)
 return element

def run():
 params=json.loads((p/'parameters_LTE.json').read_text())
 if not params['status'].startswith('numerically_converged'):raise RuntimeError('Equilibrium not converged; refusing abundance adoption')
 model=params['atmosphere']
 import hashlib
 signature=dict(model_sha256=hashlib.sha256(Path(model).read_bytes()).hexdigest(),xi=params['xi'],linelist_sha256=hashlib.sha256((p/'background_hfs.11').read_bytes()).hexdigest())
 signature_file=p/'element_cache_signature.json'
 if signature_file.exists() and json.loads(signature_file.read_text())!=signature:raise RuntimeError('Element synthesis cache has different atmosphere/xi/line data. Use a fresh cache.')
 signature_file.write_text(json.dumps(signature,indent=2))
 base_abu=np.array(synple.read_model(model)[4]);xi=params['xi'];arms=read_arms();sun=np.log10(synple.elements('husser')[2])+12
 # FWHM from accepted weak iron profiles; resolution and macroturbulence enter only as effective broadening.
 lines=json.loads((p/'iron_measurements_selected.json').read_text());rr=[r['lambda_A']/(2.35482*r['sigma_A']) for r in lines if 8<r['EW_mA']<40];R_observed=float(np.median(rr));sigma_observed=299792.458/(2.35482*R_observed);sigma_intrinsic2=1.380649e-23*params['Teff']/(55.845*1.66053906660e-27)/1e6+xi**2/2;R=min(37500.,299792.458/(2.35482*np.sqrt(max(sigma_observed**2-sigma_intrinsic2,1.))))
 coarse=np.array([-2.,-.8,0.,.6,1.2]);offset_map={element:coarse for element in FEATURES}
 if os.environ.get('HIRES_REFINE_ABUNDANCES')=='1':
  previous=json.loads((p/'element_abundances_summary.json').read_text());previous_lines=json.loads((p/'element_abundances_lines.json').read_text())
  for item in previous['results']:
   element=item['element'];fallback=[r['A_X'] for r in previous_lines if r['element']==element and r['detection_delta_chi2']>25 and r['err_A_X']<.3 and r['chi2_core']<20]
   if item.get('n',0)>0 or fallback:
    z=FEATURES[element][0];best=item['A_X'] if item.get('n',0)>0 else float(np.median(fallback));center=best-(np.log10(base_abu[z-1])+12);extra=np.round(center+np.array([-.2,0,.2]),2);offset_map[element]=np.unique(np.r_[coarse,extra])
  (p/'abundance_refinement_grid.json').write_text(json.dumps({key:value.tolist() for key,value in offset_map.items()},indent=2))
 if os.environ.get('HIRES_USE_REFINED_GRID')=='1':
  offset_map={key:np.array(value) for key,value in json.loads((p/'abundance_refinement_grid.json').read_text()).items()}
 # Lithium is not scaled with bulk metallicity: use an absolute A(Li) grid.
 offset_map['Li']=np.round(np.array([-2.,-.5,0.,.5,1.,1.5,2.,2.5])-(np.log10(base_abu[2])+12),2)
 jobs=[];windows=[]
 for element,(z,centers) in FEATURES.items():
  offsets=offset_map[element]
  for center in centers:
   half=2.5 if element=='C' else 1.15
   options=[]
   for w,f,e in arms:
    q=abs(w-center)<half
    if q.sum()>15 and w[q].min()<center-half+.12 and w[q].max()>center+half-.12:options.append((np.median(e[q]),w[q],f[q],e[q]))
   if not options:continue
   _,w,f,e=min(options,key=lambda o:o[0]);noise=1.4826*np.median(abs(np.diff(f)-np.median(np.diff(f))))/np.sqrt(2);e=np.maximum(e,noise*.5)
   windows.append((element,z,center,half,w,f,e))
   for off in offsets:jobs.append((model,xi,element,z,center,half,float(off),base_abu.tolist()))
 grouped=[]
 for element,(z,centers) in FEATURES.items():
  ww=[(c,h) for el,zz,c,h,w,y,e in windows if el==element]
  if ww:
   for off in offset_map[element]:grouped.append((model,xi,element,z,ww,float(off),base_abu.tolist()))
 with ProcessPoolExecutor(max_workers=4) as pool:
  for i,result in enumerate(pool.map(group_worker,grouped)):
   if i%5==0:print('SYNTHESIS GROUP',i,'/',len(grouped),flush=True)
 rows=[];plots=[]
 for element,z,center,half,w,y,e in windows:
  offsets=offset_map[element];models=[];ab=[]
  for off in offsets:
   s=np.load(p/'element_synthesis'/element/f'{center:.3f}'/f'd{off:+.2f}'/'spectrum.npz');sw=s['wave'];sigma=center/R/2.35482/.006;sf=gaussian_filter1d(s['flux'],sigma)/gaussian_filter1d(s['continuum'],sigma);models.append(np.interp(w,sw,sf));ab.append(float(s['AX']))
  models=np.array(models);ab=np.array(ab);interpolator=interp1d(ab,models,axis=0,kind='linear',bounds_error=True);x=w-center
  # Fit only the target's core/CH window; retain flanks to constrain local continuum.
  core=abs(x)<(.45 if element!='C' else half-.2);flanks=abs(x)>(.72 if element!='C' else half-.35);q=core|flanks
  def prediction(t):return np.interp(w-t[3],w,interpolator(t[0]))*(t[1]+t[2]*x)
  def residual(t):return np.r_[(prediction(t)-y)[q]/e[q],(t[1]-1)/.02,t[2]/.02,t[3]/.04]
  seed=float(ab[np.argmin([np.sum(np.minimum(((m-y)[q]/e[q])**2,100.)) for m in models])]);seed=float(np.clip(seed,ab[0]+1e-6,ab[-1]-1e-6))
  fit=least_squares(residual,[seed,1,0,0],bounds=([ab[0],.85,-.06,-.10],[ab[-1],1.15,.06,.10]),loss='soft_l1')
  t=fit.x;pred=prediction(t);chi=float(np.mean(((pred-y)/e)[core]**2));cov=np.linalg.pinv(fit.jac.T@fit.jac)*max(1,chi);err=float(np.sqrt(cov[0,0]));target_depth=float(np.max(models[0]-interpolator(t[0])));nullfit=least_squares(lambda u:residual(np.r_[ab[0],u]),t[1:],bounds=([.85,-.06,-.10],[1.15,.06,.10]),loss='soft_l1');nullpred=prediction(np.r_[ab[0],nullfit.x]);detection=float(np.sum(((nullpred-y)/e)[core]**2)-np.sum(((pred-y)/e)[core]**2))
  boundary=t[0]<ab[0]+.08 or t[0]>ab[-1]-.08
  status='detected_candidate' if detection>25 and err<.3 and chi<5 and not boundary else 'upper_limit_or_unreliable'
  nominal=np.median(np.diff(w));wc=w[core];coverage_ok=len(wc)>=5 and np.max(np.diff(wc))<3*nominal and np.min(abs(w-center))<1.5*nominal
  if not coverage_ok:status='insufficient_core_coverage'
  if element in ['O','K','Na']:note='Check telluric/sky/interstellar contamination and NLTE; LTE only'
  elif element=='Cu':note='Hyperfine structure not updated: provisional only';status='provisional_HFS'
  elif element in ['Ba','Eu']:note='Terrestrial isotope mixture; requires mixture sensitivity test'
  elif element=='C':note='CH; fixed oxygen and 12C/13C inherited from synthesis; conditional abundance'
  else:note=''
  upper=None
  if status=='upper_limit_or_unreliable' and chi<5 and detection<25:
   trial=np.linspace(t[0],ab[-1],60);basechi=float(np.sum(residual(t)**2))
   for axtrial in trial:
    nf=least_squares(lambda u:residual(np.r_[axtrial,u]),t[1:],bounds=([.85,-.06,-.10],[1.15,.06,.10]))
    if np.sum(nf.fun**2)-basechi>=9:upper=float(axtrial);break
  row=dict(element=element,lambda_A=center,A_X_upper_3sigma=upper,A_X=float(t[0]),err_A_X=err,X_H=float(t[0]-sun[z-1]),X_Fe=float(t[0]-sun[z-1]-params['FeH']),chi2_core=chi,core_coverage_ok=bool(coverage_ok),detection_delta_chi2=detection,continuum=float(t[1]),shift_A=float(t[3]),status=status,note=note)
  rows.append(row);plots.append((row,w,y,e,pred,np.interp(w-t[3],w,models[np.argmin(abs(ab-(t[0]-.2)))])*(t[1]+t[2]*x),np.interp(w-t[3],w,models[np.argmin(abs(ab-(t[0]+.2)))])*(t[1]+t[2]*x)));print('FIT',row,flush=True)
 (p/'element_abundances_lines.json').write_text(json.dumps(rows,indent=2));
 with (p/'element_abundances_lines.csv').open('w') as f:wr=csv.DictWriter(f,fieldnames=rows[0]);wr.writeheader();wr.writerows(rows)
 summary=[]
 for element in FEATURES:
  good=[r for r in rows if r['element']==element and r['status']=='detected_candidate']
  if not good:summary.append(dict(element=element,status='no_reliable_measurement',n=0));continue
  val=np.array([r['A_X'] for r in good]);err=np.array([max(.05,r['err_A_X']) for r in good]);med=np.median(val);keep=abs(val-med)<max(.25,3*1.4826*np.median(abs(val-med)));val=val[keep];err=err[keep];weights=1/err**2;ax=float(np.average(val,weights=weights));z=FEATURES[element][0]
  sigma=float(max(np.sqrt(1/weights.sum()),np.std(val)/np.sqrt(len(val))))
  conflicts=[r for r in rows if r['element']==element and r.get('A_X_upper_3sigma') is not None and r['core_coverage_ok'] and r['status']=='upper_limit_or_unreliable' and r['A_X_upper_3sigma']<ax-max(.15,3*sigma)]
  if conflicts:
   summary.append(dict(element=element,status='conflicting_line_constraints',n=0,A_X_candidate=ax,conflicting_limits=[dict(lambda_A=r['lambda_A'],upper_3sigma=r['A_X_upper_3sigma']) for r in conflicts]));continue
  summary.append(dict(element=element,status='LTE_candidate_pending_validation',n=len(val),A_X=ax,X_H=float(ax-sun[z-1]),X_Fe=float(ax-sun[z-1]-params['FeH']),internal_error=float(max(np.sqrt(1/weights.sum()),np.std(val)/np.sqrt(len(val))))))
 (p/'element_abundances_summary.json').write_text(json.dumps(dict(R_effective=R,R_observed_weak_Fe=R_observed,solar_scale='Husser2013 Asplund2009 mixture in Synple',results=summary),indent=2))
 with PdfPages(p/'element_synthesis_profiles.pdf') as pdf:
  for start in range(0,len(plots),9):
   fig,axs=plt.subplots(3,3,figsize=(15,10))
   for ax,(r,w,y,e,pred,low,high) in zip(axs.flat,plots[start:start+9]):
    gap=np.r_[False,np.diff(w)>3*np.median(np.diff(w))];yy=y.copy();pp=pred.copy();ll=low.copy();hh=high.copy();yy[gap]=np.nan;pp[gap]=np.nan;ll[gap]=np.nan;hh[gap]=np.nan
    ax.plot(w,yy,'k',lw=.8,label='Observed');ax.plot(w,pp,'C1',label='LTE fit');ax.plot(w,ll,'C0',alpha=.6,lw=.7,label='Lower abundance');ax.plot(w,hh,'C2',alpha=.6,lw=.7,label='Higher abundance');bounds=np.percentile(np.r_[y,pred],[1,99]);margin=max(.015,.12*(bounds[1]-bounds[0]));ax.set_ylim(bounds[0]-margin,bounds[1]+margin);ax.set_title(f"{r['element']} {r['lambda_A']:.3f} Å — A(X)={r['A_X']:.2f} ± {r['err_A_X']:.2f}\n{r['status']}",fontsize=7);ax.ticklabel_format(useOffset=False,axis='x');ax.set_xlabel('Rest air wavelength (Å)');ax.set_ylabel('Normalized flux')
   for ax in axs.flat[len(plots[start:start+9]):]:ax.axis('off')
   axs.flat[0].legend(fontsize=7);fig.tight_layout();pdf.savefig(fig);plt.close(fig)
 print('ABUNDANCES COMPLETE',flush=True)
if __name__=='__main__':
 if '--refine' in sys.argv:os.environ['HIRES_REFINE_ABUNDANCES']='1'
 if '--use-refined' in sys.argv:os.environ['HIRES_USE_REFINED_GRID']='1'
 run()
