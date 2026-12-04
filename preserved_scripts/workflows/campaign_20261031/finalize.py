from pathlib import Path
import json,shutil,sys,traceback,collections
import reduction as b
from astropy.io import fits
import numpy as np
P=b.P;R=b.R;results=json.loads((P/'red_results.json').read_text());cases=json.loads((P/'cases.json').read_text());report=[]
for case in cases:
 dst=Path(case);cfg=json.loads((dst/'config.json').read_text());selected=[r for r in results if r['exposure'] in cfg['allowed_base_exposures']];out=dst/'reduction/pipeline_inputs/makee/ccd3/fits';out.mkdir(parents=True,exist_ok=True)
 for r in selected:
  if not r.get('valid'):continue
  src=Path(r['flux']);w=src.parent
  for kind in ['Flux','Err','Flat']:
   p=next(w.glob(kind+'-*.fits'));shutil.copy2(p,out/f"{r['exposure']}_3_{kind}.fits")
  cfg['trace_plot_sources'].setdefault(r['exposure'],{})['ccd3']=str(w)
 if any(r.get('valid') for r in selected):cfg['ccds']=sorted(set(cfg['ccds']+['ccd3']))
 cfg['rv_strategy_note']+=' Red CCD recovered by fitting current-night ThAr centroids; calibration residuals and holdout tests retained. Halpha outside CCD3 coverage must trigger documented RV fallback, never a false Halpha measurement.'
 (dst/'config.json').write_text(json.dumps(cfg,indent=2));(dst/'reduction/red_recovery.json').write_text(json.dumps(selected,indent=2))
 print('FINAL PIPELINE',dst,flush=True)
 try:
  b.recover_existing.one(dst);record=dict(case=case,status='complete',products=[])
  for p in sorted((dst/'processed').glob('*final_ccd*.fits')):
   with fits.open(p) as h:
    record['products'].append(dict(file=str(p),extensions=[x.name for x in h],qa=h[0].header.get('QASTATUS')))
 except Exception as e:traceback.print_exc();record=dict(case=case,status='failed',error=str(e))
 report.append(record);(P/'final_report.json').write_text(json.dumps(report,indent=2))
# Keep masters in the visible shared calibration collection, preserving originals and provenance.
for src in (P/'masters').iterdir():
 dest=R/'calibrations/masters'/src.name
 if not dest.exists():shutil.copytree(src,dest)
for group in ['DESI','DESIRES']:
 root=R/'objects'/group;(root/'README.md').write_text('# '+group+'\n\n'+''.join(f'- [{p.name}]({p.name}/README.md)\n' for p in sorted(root.iterdir()) if p.is_dir() and (p/'identity.json').exists()))
(R/'documentation/campaign_20261031.md').write_text('# Campaign 2026-10-31\n\nSource: desi/keck_2026B_bis2. Five new coordinate-checked objects, ten exposures, two separate setups. Same-night bias/flat/arc masters retained in calibrations/masters/2026-10-31*.\n\nMAKEE full-blue recovery plus flagged edge apertures; red arcs reidentified against atlas with current-arc centroid refits and holdout residuals. All validation in .support/campaigns_20261031.\n\nHandle: pixel CCF, per-CCD two-template RV policy, error-aware clipping. Postprocessing: frozen_overlap. Interactive recipes are not auto-approved or applied.\n\nThird synthesis stage pending atmospheric parameters: no local catalogue match within 1 arcsec for any of the five objects. See third_stage_catalog_check.json.\n\n'+json.dumps(report,indent=2)+'\n')
print('FINAL REPORT',json.dumps(report),flush=True)
