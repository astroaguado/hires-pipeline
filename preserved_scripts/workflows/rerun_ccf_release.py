"""Rerun all active setups with pixel alignment and per-CCD template CCF.
Transactional per setup: retain old products until handle and postprocess pass.
"""
from pathlib import Path
import os,sys,json,subprocess,shutil,concurrent.futures,time,hashlib
R=Path(__file__).resolve().parents[2];sys.path.insert(0,str(R/'scripts/workflows'))
from project_layout import object_directories
RUN=R/'documentation/ccf_release_20261011';RUN.mkdir(parents=True,exist_ok=True)
ENV={**os.environ,'MPLCONFIGDIR':'/tmp/hires_recovery_mpl','MPLBACKEND':'Agg','OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','PYTHONUNBUFFERED':'1'}

def prepare():
 cases=[];backup={}
 for obj in object_directories(R):
  for p in sorted(obj.glob('setup*/config.json')):
   c=json.load(open(p));backup[str(p)]=c.copy();blue='ca_hk' if obj.name in ['9103','ye_6876732649422636160'] else 'g_band'
   c.update(rv_mode='pixel_ccf',rv_independent_ccds=False,rv_selection_policy='per_ccd_ccf',rv_blue_feature=blue,rv_force_ccd1_from_ccd2=False,rv_regions={'ccd1':[[3925.,3975.]] if blue=='ca_hk' else [[4200.,4350.]],'ccd2':[[5160.,5195.]],'ccd3':[[6540.,6585.]]})
   c['rv_strategy_note']='2026-10-11 recipe: optional pixel CCF alignment ENABLED; wavelength CCF with primary and secondary templates for each exposure/CCD. Prefer the primary when templates agree; resolve disagreements against LOA or same-exposure blue RV. Apply each CCD own accepted RV. Missing/unreliable CCD2/3 RV inherits valid same-exposure CCD1 RV, explicitly recorded. Halpha is measured in CCD3 only when covered; never relabel a CCD2 measurement as CCD3. Blue feature: '+blue+'. Existing explicit nightly-mean exceptions remain documented. Standard postprocessing; overlap experiments not promoted.'
   p.write_text(json.dumps(c,indent=2));cases.append(str(p.parent))
   if obj.name=='9103':
    override=obj/'rv_override.json';prior=json.load(open(override));backup[str(override)]=prior
    override.write_text(json.dumps({k:c[k] for k in ['rv_mode','rv_selection_policy','rv_independent_ccds','rv_blue_feature','rv_regions','rv_strategy_note','rv_nightly_mean_overrides'] if k in c},indent=2))
 (RUN/'previous_configs.json').write_text(json.dumps(backup,indent=2));cases.sort(key=lambda s:(0 if 'ye_6876732649422636160/setup01' in s else 1 if '/9103/' in s else 2,s));(RUN/'cases.json').write_text(json.dumps(cases,indent=2))
 (RUN/'source_hashes.json').write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (R.parent/'HIRES_keck_shared').glob('hires_*.py')},indent=2));return cases

def worker(case):
 from astropy.io import fits
 import numpy as np
 case=Path(case);cfg=json.load(open(case/'config.json'));out=Path(cfg['output_dir']);tmp=case/'.ccf_rerun_staging_20261011';tmp.mkdir(exist_ok=False);staged=tmp/'processed';staged.mkdir()
 trace=out/'detector_traces'
 if trace.exists():shutil.copytree(trace,staged/'detector_traces',copy_function=os.link)
 cfg.update(output_dir=str(staged),detector_trace_plots=False);(tmp/'config.json').write_text(json.dumps(cfg,indent=2));log=RUN/(case.parent.name+'__'+case.name+'.log')
 with log.open('w') as fh:
  result=subprocess.run([sys.executable,str(R.parent/'desi/HIRES_recovery_20261005/recover_existing.py'),'one',str(tmp)],env=ENV,stdout=fh,stderr=subprocess.STDOUT)
 if result.returncode:return dict(case=str(case),status='failed',returncode=result.returncode,log=str(log),previous_products_retained=True)
 finals=list(staged.glob('*final_ccd*.fits'));rv=json.load(open(next(staged.glob('*rv_details.json'))));accepted=sum(any(z.get('chosen_rv')is not None for z in arms.values()) for arms in rv['exposures'].values());counts={}
 assert finals and accepted
 for p in finals:
  with fits.open(p) as hd:
   d=hd[1].data;assert np.all(np.diff(d['WAVE'])>0);assert (np.isfinite(d['FLUX'])&(d['ERR']>0)).any()
 for p in staged.glob('*coadd_ccd*.fits'):
  with fits.open(p) as hd:counts[p.stem[-4:]]=int(np.nanmax(hd['NEXP'].data))
 # Rewrite paths that referred to the temporary output location.
 for p in staged.rglob('*'):
  if p.is_file() and p.suffix in {'.json','.txt','.csv','.md'}:
   s=p.read_text();t=s.replace(str(staged),str(out))
   if t!=s:p.write_text(t)
 used=staged/'handle_config_used.json'
 if used.exists():
  c=json.load(open(used));c['output_dir']=str(out);used.write_text(json.dumps(c,indent=2))
 complete=json.load(open(tmp/'complete.json'));complete=json.loads(json.dumps(complete).replace(str(staged),str(out)))
 # Preserve historical logs, but not obsolete native-fit diagnostic products.
 if (out/'logs').exists():shutil.copytree(out/'logs',staged/'logs',dirs_exist_ok=True)
 (staged/'logs').mkdir(exist_ok=True);shutil.copy2(log,staged/'logs/ccf_release_20261011.log')
 old=case/'.previous_processed_during_ccf_swap';assert not old.exists();out.rename(old)
 try:staged.rename(out)
 except BaseException:old.rename(out);raise
 (case/'complete.json').write_text(json.dumps(complete,indent=2));shutil.rmtree(old);shutil.rmtree(tmp)
 return dict(case=str(case),status='complete',accepted_exposures=accepted,input_exposures=len(rv['exposures']),finals=len(finals),nexp_max=counts,donated_arms=sum(z.get('chosen_source')=='same_exposure_ccd1' for arms in rv['exposures'].values() for z in arms.values()),log=str(log))

def main():
 cases=json.load(open(RUN/'cases.json'));state={'started':time.strftime('%Y-%m-%d %H:%M:%S'),'total':len(cases),'running':True,'results':[]}
 def save():
  p=RUN/'status.tmp';p.write_text(json.dumps(state,indent=2));p.replace(RUN/'status.json')
 save()
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
  jobs={pool.submit(worker,c):c for c in cases}
  for job in concurrent.futures.as_completed(jobs):
   try:result=job.result()
   except Exception as exc:result={'case':jobs[job],'status':'failed','error':repr(exc),'previous_products_retained':True}
   state['results'].append(result);save();print(result,flush=True)
 state['running']=False;state['finished']=time.strftime('%Y-%m-%d %H:%M:%S');save()
 # Update global inventories only when every replacement is valid.
 if all(x['status']=='complete' for x in state['results']):
  for script in [R/'.support/release_20261009/audit_release.py',R/'documentation/organization_20261009/validate_structure.py']:
   with (RUN/(script.stem+'.log')).open('w') as fh:r=subprocess.run([sys.executable,str(script)],env=ENV,stdout=fh,stderr=subprocess.STDOUT)
   state[script.stem+'_returncode']=r.returncode;save()
if __name__=='__main__':
 if '--prepare' in sys.argv:print('Prepared',len(prepare()))
 else:main()
