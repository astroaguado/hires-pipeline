from pathlib import Path
import sys,json,shutil
from astropy.io import fits
import stage_new,recover_existing as runner
ROOT=Path(__file__).resolve().parent;R=ROOT/'ye36160_july';s=json.loads((R/'science.json').read_text())[0];exp=s['exposure']
sys.path.insert(0,str(ROOT.parent.parent/'HIRES_keck_shared/hires_makee_recovery'));import edge_extract
edge_extract.run(dict(s,setup=s['night']),R)
old=ROOT.parent/'keck_2026B_bis/targets/ye_36160';dst=old/'full_july_recovery_20261005';dst.mkdir(exist_ok=True);inp=dst/'pipeline_inputs'
for p in (old/'pipeline_inputs').rglob('*.fits*'):
 out=inp/p.relative_to(old/'pipeline_inputs');out.parent.mkdir(parents=True,exist_ok=True)
 if exp not in p.name and not out.exists():out.symlink_to(p.resolve())
for c,arm in enumerate(['blue','green','red'],1):
 out=inp/'makee'/f'ccd{c}'/'fits';out.mkdir(parents=True,exist_ok=True)
 if c==3:
  for p in (old/'pipeline_inputs/makee/ccd3/fits').glob(exp+'*'):
   dest=out/p.name
   if not dest.exists():dest.symlink_to(p.resolve())
  continue
 candidates=[w for w in (R/'makee_work'/exp).glob(arm+'*')if (w/'quality.json').exists()and json.loads((w/'quality.json').read_text()).get('valid')];w=max(candidates,key=stage_new.score);a={};h={}
 for kind in ['Flux','Err','Flat']:a[kind],h[kind]=fits.getdata(next(w.glob(kind+'-*.fits')),header=True)
 if c==1:a,h=stage_new.extras(a,h,R/'forced_edges'/exp/'blue_counts_lambda.fits',w)
 for kind in a:fits.PrimaryHDU(a[kind].astype('float32'),header=h[kind]).writeto(out/f'{exp}_{c}_{kind}.fits',overwrite=True)
cfg=json.loads((old/'config.json').read_text());cfg.update(base_path=str(inp),output_dir=str(dst/'outputs'),rv_mode='pixel_ccf');(dst/'config.json').write_text(json.dumps(cfg,indent=2));(R/'combined_experiment.json').write_text(json.dumps(dict(experiment=str(dst)),indent=2))
runner.all_cases([dict(target='ye_36160_July_reextracted',experiment=str(dst))])
