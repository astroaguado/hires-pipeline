from pathlib import Path
import sys,json,shutil,concurrent.futures,traceback
import reduction as b
from astropy.coordinates import SkyCoord
import astropy.units as u
R=b.R;P=b.P
rows=json.loads((P/'raw_inventory.json').read_text());groups,excluded=b.plan(rows,['2026-10-31']);todo=[]
for g in groups:
 if g['missing']:raise RuntimeError(str(g['missing']))
 todo+=b.prepare(g)
(P/'science.json').write_text(json.dumps(todo,indent=2))
def job(s):
 try:return b.worker(s,{})
 except Exception as e:traceback.print_exc();return dict(exposure=s['exposure'],status='failed',error=str(e))
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:results=list(pool.map(job,todo))
(P/'reduction_results.json').write_text(json.dumps(results,indent=2));cases=[]
for target in sorted(set(s['target'] for s in todo)):
 ss=[s for s in todo if s['target']==target];rr=[r for r in results if r['exposure'] in [s['exposure'] for s in ss]]
 if any(r['status']!='staged' for r in rr):print('INCOMPLETE',target,flush=True);continue
 survey='DESIRES' if target.startswith('DESIRES') else 'DESI';name=target if survey=='DESIRES' else target.removeprefix('DESI');root=R/'objects'/survey/name
 assert not root.exists(),root
 root.mkdir(parents=True);raw=next(x for x in rows if x['id']==ss[0]['exposure']);coord=SkyCoord(raw['ra'],raw['dec'],unit=(u.hourangle,u.deg));(root/'identity.json').write_text(json.dumps(dict(name=name,aliases=[name,target],ra=coord.ra.deg,dec=coord.dec.deg,survey=survey,survey_classification_reason='Target label and user campaign description, 2026-10-31'),indent=2))
 setup=f"setup01_b2x2_C5_e{raw['ech']:.3f}_x{raw['xd']:.3f}";dst=root/setup;red=dst/'reduction';red.mkdir(parents=True);source=Path(rr[0]['experiment']);shutil.copytree(source/'pipeline_inputs',red/'pipeline_inputs',symlinks=False)
 (red/'input_manifest.json').write_text(json.dumps(rr,indent=2));(red/'raw_sources.json').write_text(json.dumps([x for x in rows if x['id'] in [s['exposure'] for s in ss]],indent=2))
 ccds=sorted(p.name for p in (red/'pipeline_inputs/makee').iterdir());cfg=dict(base_path=str(red/'pipeline_inputs'),dates=[''],ccds=ccds,target_label=name+'_'+setup,allowed_base_exposures=[s['exposure'] for s in ss],output_dir=str(dst/'processed'),rv_mode='pixel_ccf',rv_selection_policy='per_ccd_ccf',rv_blue_feature='g_band',rv_regions={'ccd1':[[4200.,4350.]],'ccd2':[[5160.,5195.]],'ccd3':[[6540.,6585.]]},coadd_scale_to_reference=True,coadd_union_orders=True,coadd_rejection_mode='error_aware',coadd_sigma_clip=5.,coadd_bad_order_fraction=.2,trace_plot_sources={r['exposure']:{'ccd'+str(a['ccd']):a['source'] for a in r['arms'] if 'source' in a and a['ccd']==1} for r in rr},rv_strategy_note='2026-10-31: pixel alignment enabled; two-template CCF and independent accepted per-CCD RV; explicit fallback only. Same-night/setup masters; recovered blue orders retain experimental provenance.')
 (dst/'config.json').write_text(json.dumps(cfg,indent=2));(root/'README.md').write_text(f'# {name}\n\n2026-10-31; {len(ss)} exposures. Survey: {survey}.\n\nSetup: [{setup}]({setup}/).\n');cases.append(str(dst))
(P/'cases.json').write_text(json.dumps(cases,indent=2))
for case in cases:
 print('PIPELINE',case,flush=True)
 try:b.recover_existing.one(case);print('COMPLETE',case,flush=True)
 except Exception:traceback.print_exc()
