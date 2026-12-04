from pathlib import Path
import sys,json,shutil
import numpy as np
from astropy.io import fits
R=Path(__file__).resolve().parent;SH=R.parent.parent/'HIRES_keck_shared';sys.path.insert(0,str(SH/'hires_makee_recovery'));import edge_extract as edge
sys.path.insert(0,str(SH));import hires_handle_base as b

from staging import extras, score

def main():
 science=json.loads((R/'science.json').read_text());groups={};manifest=[]
 aliases={'033174799583191':'3191_202505','033349744002951':'2951_20250502','043021238772505':'2505_20250503'}
 for s in science:
  exp=s['exposure'];label=aliases.get(s['target'],s['target']+'_'+s['night'].replace('-',''));dst=R/'targets'/label
  g=groups.setdefault(label,dict(exposures=[],ccds=set(),nights=set()));g['exposures'].append(exp);g['nights'].add(s['night'])
  for c,arm in enumerate(['blue','green','red'],1):
   candidates=[]
   for w in (R/'makee_work'/exp).glob(arm+'*'):
    q=w/'quality.json'
    if q.exists()and json.loads(q.read_text()).get('valid'):candidates.append(w)
   if not candidates:
    manifest.append(dict(exposure=exp,ccd=c,included=False,reason='No valid calibrated MAKEE extraction'));continue
   w=max(candidates,key=score);a={};h={}
   for kind in ['Flux','Err','Flat']:a[kind],h[kind]=fits.getdata(next(w.glob(kind+'-*.fits')),header=True)
   nextra=0
   if c==1 and s['night']!='2025-11-11' and len(a['Flux'])>=25:
    # edge extractor operates on blue_full, calibrated with the matching night.
    model=edge.run(dict(s,setup=s['night'],blue_work=str(w)),R)
    a,h=extras(a,h,R/'forced_edges'/exp/'blue_counts_lambda.fits',w);nextra=2
   out=dst/'pipeline_inputs/makee'/f'ccd{c}'/'fits';out.mkdir(parents=True,exist_ok=True)
   for kind in a:fits.PrimaryHDU(a[kind].astype('float32'),header=h[kind]).writeto(out/f'{exp}_{c}_{kind}.fits',overwrite=True)
   g['ccds'].add(f'ccd{c}');manifest.append(dict(exposure=exp,ccd=c,included=True,source=str(w),orders=len(a['Flux']),extra_orders=nextra))
 for label,g in groups.items():
  g['ccds']=sorted(g['ccds']);g['nights']=sorted(g['nights']);dst=R/'targets'/label
  cfg=dict(base_path=str(dst/'pipeline_inputs'),dates=[''],ccds=g['ccds'],target_label=label,allowed_base_exposures=g['exposures'],output_dir=str(dst/'outputs'),rv_mode='pixel_ccf',rv_regions={'ccd1':[[3925.,3975.]],'ccd2':[[5140.,5215.],[5800.,6000.]],'ccd3':[[6600.,7000.]]},coadd_min_valid_fraction=.2)
  (dst/'config.json').write_text(json.dumps(cfg,indent=2))
 (R/'new_groups.json').write_text(json.dumps(groups,indent=2));(R/'new_input_manifest.json').write_text(json.dumps(manifest,indent=2))
 print('GROUPS',len(groups),flush=True)
if __name__=='__main__':main()
