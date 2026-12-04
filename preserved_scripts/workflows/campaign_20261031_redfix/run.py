from pathlib import Path
import sys,json,shutil,concurrent.futures,traceback,csv,datetime
import numpy as np
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u
import reduction as b
from orientation import correct
sys.path.insert(0,str(b.SH/'hires_makee_recovery'));import arc_reidentify as ar
P=b.P;R=b.R;old=R/'.support/campaigns_20261031';rows=[]
for p in (R.parent/'desi/keck_2026B_bis2/raw').rglob('*.fits*'):
 h=fits.getheader(p);r=dict(file=str(p),id=h.get('KOAID',p.name).removesuffix('.fits'),night=h.get('DATE-OBS'),target=h.get('TARGNAME'),obstype=h.get('OBSTYPE'),binning=h.get('BINNING','').replace(' ',''),decker=h.get('DECKNAME'),ech=h.get('ECHANGL'),xd=h.get('XDANGL'),filter1=h.get('FIL1NAME'),filter2=h.get('FIL2NAME'),exptime=h.get('EXPTIME'),ra=h.get('RA'),dec=h.get('DEC'));rows.append(r)
(P/'original_inventory.json').write_text(json.dumps(rows,indent=2))
for r in rows:
 if r['obstype']=='Object':
  src=r['file'];dest=P/'oriented_raw'/(r['id']+'.fits');correct(src,dest);r['original_file']=src;r['file']=str(dest)
(P/'raw_inventory.json').write_text(json.dumps(rows,indent=2));groups,excluded=b.plan(rows,['2026-10-31']);(P/'plan.json').write_text(json.dumps(dict(groups=groups,excluded=excluded),indent=2));todo=[]
for g in groups:
 assert not g['missing'],g['missing']
 # Master creation and the permutation commute: use flipped same-night masters.
 for kind in ['bias','flat','arc']:
  master_group=next(p for p in (old/'masters').iterdir() if f"__e{g['ech']:.3f}__" in p.name)
  source=master_group/f'master_{kind}_raw.fits';correct(source,P/'masters'/g['setup']/source.name)
 todo+=b.prepare(g)
(P/'science.json').write_text(json.dumps(todo,indent=2))
def job(s):
 try:
  r=b.worker(s,{})
  if not any(x.get('ccd')==3 and 'source' in x for x in r['arms']):
   work=P/'makee_work'/s['exposure']/'red_full';dest=work.with_name('red_reidentified');ar.calibrate(work,old/'red_reference_union_b2.fits',dest,b.red.qa.quality,'red');q=json.loads((dest/'quality.json').read_text());assert q['valid'],q
   for name in ['obj','star','bias','flat','arc']:
    p=dest/(name+'.fits')
    if not p.exists():p.symlink_to((work/(name+'.fits')).resolve())
   out=Path(r['experiment'])/'pipeline_inputs/makee/ccd3/fits';out.mkdir(parents=True,exist_ok=True)
   for kind in ['Flux','Err','Flat']:shutil.copy2(next(dest.glob(kind+'-*.fits')),out/f"{s['exposure']}_3_{kind}.fits")
   r['arms']=[x for x in r['arms'] if x['ccd']!=3]+[dict(ccd=3,source=str(dest),method='CCD3 orientation restored; current ThAr centroid refit')]
  (P/'makee_work'/s['exposure']/'staging_redfix.json').write_text(json.dumps(r,indent=2));return r
 except Exception as e:traceback.print_exc();return dict(exposure=s['exposure'],status='failed',error=str(e))
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:results=list(pool.map(job,todo))
(P/'reduction_results.json').write_text(json.dumps(results,indent=2));cases=[];reduction_only=[]
for target in sorted(set(s['target'] for s in todo)):
 ss=[s for s in todo if s['target']==target];rr=[r for r in results if r['exposure'] in [s['exposure'] for s in ss]]
 if any(r['status']!='staged' for r in rr):print('INCOMPLETE',target,flush=True);continue
 raw=next(x for x in rows if x['id']==ss[0]['exposure']);coord=SkyCoord(raw['ra'],raw['dec'],unit=(u.hourangle,u.deg))
 if target=='J0815':name='J0815+4729';root=R/'objects'/name;survey='Standalone';num=3
 elif target=='ye_10464':name='ye_661469566820910464';root=R/'objects/Gaia_XP'/name;survey='Gaia_XP';num=1
 elif target.startswith('2MASS'):name=target;root=R/'objects'/name;survey='Standalone';num=1
 else:survey='DESIRES' if target.startswith('DESIRES') else 'DESI';name=target if survey=='DESIRES' else target.removeprefix('DESI');root=R/'objects'/survey/name;num=1
 root.mkdir(parents=True,exist_ok=True)
 if not (root/'identity.json').exists():
  ident=dict(name=name,aliases=sorted(set([name,target])),ra=coord.ra.deg,dec=coord.dec.deg,survey=survey,survey_classification_reason='User campaign description and local coordinate crossmatch, 2026-10-31')
  if target=='ye_10464':ident.update(gaia_dr3_source_id='661469566820910464',gaia_identification=dict(source=str(b.SH/'catalogs/golden_marked.csv'),method='coordinate_match'))
  (root/'identity.json').write_text(json.dumps(ident,indent=2))
 setup=f"setup{num:02d}_b2x2_C5_e{raw['ech']:.3f}_x{raw['xd']:.3f}";dst=root/setup;dst.mkdir(parents=True,exist_ok=True)
 if (dst/'processed').exists() or (dst/'reduction').exists():
  archive=dst/'archive/pre_red_orientation_20261031';archive.mkdir(parents=True,exist_ok=True)
  for part in ['processed','reduction','config.json','complete.json']:
   f=dst/part
   if f.exists():assert not (archive/part).exists();shutil.move(f,archive/part)
  (archive/'SUPERSEDED.md').write_text('Superseded: CCD3 crossover-cable orientation was not restored. Do not use these products. Replacement in setup processed/.\n')
 red=dst/'reduction';red.mkdir();source=Path(rr[0]['experiment']);shutil.copytree(source/'pipeline_inputs',red/'pipeline_inputs',symlinks=False)
 # Explicitly restrict the copied inputs to this target's exposure list.
 assert all(p.name.split('_')[0] in [s['exposure'] for s in ss] for p in (red/'pipeline_inputs').rglob('*Flux.fits'))
 (red/'input_manifest.json').write_text(json.dumps(rr,indent=2));(red/'raw_sources.json').write_text(json.dumps([x for x in rows if x['id'] in [s['exposure'] for s in ss]],indent=2))
 (red/'README.md').write_text('# Corrected reduction\n\nOriginal science and calibration data retained. CCD3 active DATASEC columns reversed before MAKEE; overscan and CCD1/2 unchanged. Orientation provenance and arc validation in HIRES_definitivo/.support/campaigns_20261031_redfix/.\n')
 if target.startswith('2MASS'):
  reduction_only.append(str(dst));(dst/'README.md').write_text('# '+name+'\n\nReduction only, per user instruction. No handle, postprocessing or synthesis.\n');continue
 cfg=dict(base_path=str(red/'pipeline_inputs'),dates=[''],ccds=['ccd1','ccd2','ccd3'],target_label=name+'_'+setup,allowed_base_exposures=[s['exposure'] for s in ss],output_dir=str(dst/'processed'),rv_mode='pixel_ccf',rv_selection_policy='per_ccd_ccf',rv_blue_feature='ca_hk' if target=='DESI02421' else 'g_band',rv_regions={'ccd1':[[3925.,3975.]] if target=='DESI02421' else [[4200.,4350.]],'ccd2':[[5160.,5195.]],'ccd3':[[6540.,6585.]]},coadd_scale_to_reference=True,coadd_union_orders=True,coadd_rejection_mode='error_aware',coadd_sigma_clip=5.,coadd_bad_order_fraction=.2,trace_plot_sources={},trace_plot_roots=[str(P)],rv_strategy_note='2026-10-31 corrected reduction: CCD3 crossover cable DATASEC column reversal restored before MAKEE (science, trace reference, bias, flat, arc). Pixel CCF enabled; independent accepted per-CCD two-template RV, documented blue fallback when local window unavailable. '+('CCD1 Ca H/K 3925–3975 A replaces unreliable G-band CCF.' if target=='DESI02421' else 'CCD1 G band.'))
 if target=='DESI02421':cfg.update(rv_adopt_loa_all_ccds=False,rv_loa_override_reason='',rv_blue_feature='h_beta',rv_regions={'ccd1':[[4840.,4880.]],'ccd2':[[5160.,5195.]],'ccd3':[[6540.,6585.]]},rv_reddest_order_containing={'ccd1':4861.33},rv_template_arm_map={'ccd1':'ccd2'},rv_strategy_note='User instruction 2026-11-01: CCD1 H beta, reddest containing order for RV only; CCD2 Mg; fixed LOA disabled. Pixel CCF retained; CCD3 standard H alpha or blue fallback.')
 for r in rr:
  exp=r['exposure'];cfg['trace_plot_sources'][exp]={}
  for a in r['arms']:
   if 'source' not in a:continue
   src=Path(a['source']);cfg['trace_plot_sources'][exp]['ccd'+str(a['ccd'])]=str(src.parent if src.is_file() else src)
 (dst/'config.json').write_text(json.dumps(cfg,indent=2));(dst/'README.md').write_text(f'# {name} — {setup}\n\nNight UTC 2026-10-31, {len(ss)} exposures. CCD3 orientation corrected before extraction. [Processed](processed/) · [Reduction](reduction/).\n\nNo observations from other setups are combined.\n');cases.append(str(dst))
(P/'cases.json').write_text(json.dumps(cases,indent=2));(P/'reduction_only.json').write_text(json.dumps(reduction_only,indent=2));report=[]
for case in cases:
 print('PIPELINE',case,flush=True)
 try:b.recover_existing.one(case);r=dict(case=case,status='complete')
 except Exception as e:traceback.print_exc();r=dict(case=case,status='failed',error=str(e))
 report.append(r);(P/'pipeline_results.json').write_text(json.dumps(report,indent=2))
print('FINISHED',report,flush=True)
