from pathlib import Path
import sys,json,shutil
from astropy.io import fits
import reduce_campaigns as red
import stage_new
import recover_existing as runners
ROOT=Path(__file__).resolve().parent;R=ROOT/'halpha_raw_only';red.R=R
science=json.loads((R/'science.json').read_text())
for s in science:
 if s['night']=='2026-01-12':
  w=R/'makee_work'/s['exposure']/'green_edge';backup=w.with_name('excluded_green_edge_wrong_origin')
  if w.exists()and not backup.exists():shutil.move(w,backup)
  red.run(s,'green',edge=True)
groups={}
wrappers=ROOT.parent.parent/'HIRES_keck_shared/prueba_masiva/generated_handles_all'
for s in science:
 label=s['target']+'_'+s['night'].replace('-','');dst=R/'targets'/label;g=groups.setdefault(label,dict(exposures=[],ccds=set()));g['exposures'].append(s['exposure'])
 wrapper=next(wrappers.glob(s['target']+'__*_red.py'));cfg=runners.config_from_wrapper(wrapper);inp=Path(cfg['base_path'])
 for c in [1,2,3]:
  out=dst/'pipeline_inputs/makee'/f'ccd{c}'/'fits';out.mkdir(parents=True,exist_ok=True)
  if c==2:
   candidates=[R/'makee_work'/s['exposure']/n for n in ['green_full','green_edge']];candidates=[w for w in candidates if (w/'quality.json').exists()and json.loads((w/'quality.json').read_text()).get('valid')]
   if not candidates:continue
   w=max(candidates,key=stage_new.score)
   for kind in ['Flux','Err','Flat']:
    source=next(w.glob(kind+'-*.fits'));shutil.copy2(source,out/f"{s['exposure']}_{c}_{kind}.fits")
   g['ccds'].add('ccd2')
  else:
   ps=list(inp.rglob(f"{s['exposure']}_{c}_*.fits*"))
   for p in ps:
    dest=out/p.name
    if not dest.exists():dest.symlink_to(p.resolve())
   if ps:g['ccds'].add(f'ccd{c}')
cases=[]
for label,g in groups.items():
 dst=R/'targets'/label;cfg=dict(base_path=str(dst/'pipeline_inputs'),dates=[''],ccds=sorted(g['ccds']),target_label=label,allowed_base_exposures=g['exposures'],output_dir=str(dst/'outputs'),rv_mode='pixel_ccf')
 (dst/'config.json').write_text(json.dumps(cfg,indent=2));cases.append(dict(target=label,experiment=str(dst)))
(R/'cases.json').write_text(json.dumps(cases,indent=2));runners.all_cases(cases)
