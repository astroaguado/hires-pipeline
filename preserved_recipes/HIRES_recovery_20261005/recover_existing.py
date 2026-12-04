"""Reprocess existing extractions in separate, discoverable experiment folders."""
from pathlib import Path
import ast,json,sys,os,subprocess,concurrent.futures,importlib.util,traceback
R=Path(__file__).resolve().parent;SH=R.parent.parent/'HIRES_keck_shared'
sys.path.insert(0,str(SH));import hires_handle_base as base

def config_from_wrapper(p):
 env={'Path':Path,'str':str,'set':set}
 for node in ast.parse(p.read_text()).body:
  if isinstance(node,ast.Assign) and len(node.targets)==1 and isinstance(node.targets[0],ast.Name) and node.targets[0].id in ['OUTPUT_DIR','CONFIG']:
   env[node.targets[0].id]=eval(compile(ast.Expression(node.value),str(p),'eval'),env)
 return env.get('CONFIG')

def prepare():
 scripts=list((SH/'prueba_masiva/generated_handles_all').glob('*.py'))
 for folder in ['keck_2026A_bis2','keck_2026A_bis3','keck_2026A_bis4','keck_2026A','keck_2025A']:
  scripts+=list((R.parent/folder).glob('hires_handle*.py'))
 cases=[];seen=set();skips=[]
 for p in scripts:
  if any(z in p.name for z in ['desirv_test','redsalvage','native','9103']):continue
  try:
   cfg=config_from_wrapper(p)
   if not cfg:continue
   old=Path(cfg['output_dir']).expanduser()
   if str(old)in seen:continue
   seen.add(str(old))
   # Cases already covering Halpha require no rerun for this recovery.
   from astropy.io import fits
   import numpy as np
   had=False
   for f in old.glob('*coadd_ccd*.fits'):
    with fits.open(f)as h:
     w=h['WAVE'].data;e=h['ERR'].data;y=h['FLUX'].data
     if (np.isfinite(y)&(e>0)&(w>6561)&(w<6565)).sum()>20:had=True
   if had:continue
   c=base.build_config(**cfg);base.apply_runtime_config(c);tree=base.inspect_makee_tree(Path(c['base_path']),c['dates'],c['ccds'])
   if c.get('allowed_base_exposures'):tree=base.filter_tree_to_allowed_exposures(tree,c['allowed_base_exposures'])
   spectra=base.load_all_spectra(tree)
   ha=any((np.isfinite(z['flux'])&(z['err']>0)&(z['wave']>6550)&(z['wave']<6580)).sum()>30 for pay in spectra.values()for z in pay.values())
   if not ha:skips.append(dict(wrapper=str(p),reason='No existing extraction covering Halpha; requires raw extraction or unavailable setup'));continue
   if not spectra:continue
   dst=old/'halpha_recovery_20261005';dst.mkdir(parents=True,exist_ok=True)
   cfg.update(output_dir=str(dst/'outputs'),rv_mode='pixel_ccf',coadd_min_valid_fraction=.2,coadd_union_orders=True,coadd_preserve_regions=[(6550,6580)],coadd_preserve_min_pixels=30)
   for key in ['allowed_base_exposures','bad_exposures','expected_products']:
    if isinstance(cfg.get(key),set):cfg[key]=sorted(cfg[key])
   (dst/'config.json').write_text(json.dumps(cfg,indent=2));cases.append(dict(wrapper=str(p),old_output=str(old),experiment=str(dst),target=cfg.get('target_label')))
  except Exception as e:skips.append(dict(wrapper=str(p),reason=repr(e)))
 (R/'existing_cases.json').write_text(json.dumps(cases,indent=2));(R/'existing_skips.json').write_text(json.dumps(skips,indent=2));print('Prepared',len(cases),'skipped',len(skips),flush=True);return cases

def one(dst, runtime_overrides=None):
 dst=Path(dst);cfg=json.loads((dst/'config.json').read_text())
 if runtime_overrides:cfg.update(runtime_overrides)
 base.main(cfg)
 import hires_postprocess as post
 post.main(input_dir=Path(cfg['output_dir']),output_dir=Path(cfg['output_dir']))
 from astropy.io import fits
 import numpy as np
 check={}
 for f in Path(cfg['output_dir']).glob('*coadd_ccd*.fits'):
  with fits.open(f)as h:
   w=h['WAVE'].data;e=h['ERR'].data;y=h['FLUX'].data;n=h['NEXP'].data;g=np.isfinite(w)&np.isfinite(y)&(e>0);ha=g&(w>6561)&(w<6565)
   check[f.name]=dict(wmin=float(w[g].min())if g.any()else None,wmax=float(w[g].max())if g.any()else None,ha_pixels=int(ha.sum()),ha_nexp_max=int(n[ha].max())if ha.any()else 0)
 finals=list(Path(cfg['output_dir']).glob('*final_ccd*.fits'));assert finals,'No postprocessing outputs'
 (dst/'complete.json').write_text(json.dumps(dict(products=check,finals=list(map(str,finals))),indent=2))

def all_cases(cases):
 env={**os.environ,'MPLCONFIGDIR':'/tmp/hires_recovery_mpl','MPLBACKEND':'Agg','OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'}
 def job(c):
  dst=Path(c['experiment'])
  if (dst/'complete.json').exists():return dict(c,status='cached')
  print('START',c['target'],flush=True)
  with (dst/'run.log').open('w')as f:p=subprocess.run([sys.executable,__file__,'one',str(dst)],env=env,stdout=f,stderr=subprocess.STDOUT)
  print('DONE',c['target'],p.returncode,flush=True);return dict(c,returncode=p.returncode)
 with concurrent.futures.ThreadPoolExecutor(max_workers=3)as pool:results=list(pool.map(job,cases))
 (R/'existing_results.json').write_text(json.dumps(results,indent=2))
if __name__=='__main__':
 if len(sys.argv)>1 and sys.argv[1]=='one':one(sys.argv[2])
 else:
  cases=prepare();all_cases(cases[:1]if len(sys.argv)>1 and sys.argv[1]=='trial'else cases)
