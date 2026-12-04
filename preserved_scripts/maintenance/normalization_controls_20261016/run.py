from pathlib import Path
import sys,json,hashlib,copy,shutil
import numpy as np
from astropy.io import fits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0,'/home/aguado/Desktop/HIRES_keck_shared')
import hires_frozen_merge as fm
import hires_order_merge as om
ROOT=Path('/home/aguado/Desktop/HIRES_definitivo/objects/DESI')
obj=sys.argv[1];setup=next((ROOT/obj).glob('setup*'));src=setup/'processed';out=setup/'experiments/normalization_control_20261016';out.mkdir(parents=True,exist_ok=True)
rows=[]
for ccd in range(1,4):
 source=next(src.glob(f'*coadd_ccd{ccd}.fits'));snapshot=out/'inputs'/source.name;snapshot.parent.mkdir(exist_ok=True)
 if not snapshot.exists():shutil.copy2(source,snapshot)
 assert fm.sha(source)==fm.sha(snapshot)
 n=fm.normalize(snapshot);base,data=fm.merge(n)
 factors,report=om.match_overlaps(data,data['grid'])
 candidate=copy.deepcopy(n)
 for i,w in enumerate(n['wave']):
  fac=np.interp(w,data['grid'],factors[i]);candidate['flux'][i]/=fac;candidate['err'][i]/=fac;candidate['continuum'][i]*=fac
 result,dd=fm.merge(candidate);checks=fm.line_checks(candidate,dd,result)
 maxbias=max((abs(x['area_bias']) for x in checks),default=0)
 dest=out/source.name.replace('coadd','final');fm.write(dest,snapshot,candidate,result)
 with fits.open(dest,mode='update') as hd:
  hd[0].header['TESTONLY']=True;hd[0].header['CNORM']='Legacy continuum plus constrained relative overlap correction';hd[0].header['MERGEALG']='EXPERIMENT_RELATIVE';hd[0].header['RESPACC']=report['accepted'];hd[0].add_checksum()
 previous=fits.getdata(next(src.glob(f'*final_ccd{ccd}.fits')),1)
 fig,axs=plt.subplots(3,1,figsize=(15,9),sharex=True)
 for ax,w,f,title in [(axs[0],previous['WAVE'],previous['FLUX'],'Current production'),(axs[1],base['wave'],base['flux'],'Same-input baseline'),(axs[2],result['wave'],result['flux'],'Constrained relative continuum experiment')]:
  ax.plot(w,f,lw=.35);ax.axhline(1,color='gray',lw=.5);ax.set(ylabel='Normalized flux',title=title,ylim=(.2,1.4))
 axs[-1].set_xlabel('Rest air wavelength (Å)');fig.suptitle(f'{obj} CCD{ccd}');fig.tight_layout();fig.savefig(out/f'comparison_ccd{ccd}.png',dpi=140);plt.close(fig)
 fig,ax=plt.subplots(figsize=(13,4))
 for w,fac in zip(n['wave'],factors):
  good=np.isfinite(w);lo=np.nanmin(w);hi=np.nanmax(w);g=(data['grid']>=lo)&(data['grid']<=hi)
  ax.plot(data['grid'][g],fac[g],lw=.7)
 ax.set(xlabel='Rest air wavelength (Å)',ylabel='Continuum correction factor',title=f'{obj} CCD{ccd}: per-order corrections');fig.tight_layout();fig.savefig(out/f'corrections_ccd{ccd}.png',dpi=130);plt.close(fig)
 row=dict(ccd=ccd,source=str(source),sha256=fm.sha(source),orders=len(n['wave']),relative_fit=report,max_line_area_bias=maxbias,correction_min=float(np.nanmin(factors)),correction_max=float(np.nanmax(factors)),line_checks=checks)
 rows.append(row);(out/'report.json').write_text(json.dumps(rows,indent=2));print(obj,ccd,report.get('status'),report.get('heldout_before'),report.get('heldout_after'),maxbias,flush=True)
(out/'README.md').write_text('''# Normalization quality control — first experiment

Inputs are frozen coadds in inputs/ with SHA256 in report.json. No RV, exposure combination or MAKEE changes. The three comparisons distinguish current production, a regenerated frozen_overlap baseline and the candidate on identical inputs.

The candidate reuses hires_order_merge.match_overlaps: smooth regularized relative log-response, protected broad spectral windows, binned overlap constraints, capped corrections (15%), constant continuation beyond overlap constraint support. Corrections divide flux AND error and multiply the native continuum. Coaddition is then recomputed using the existing covariance-aware footprint merge. Native normalized orders and continuum are included in the experimental FITS.

IMPORTANT: the held-out blocks select polynomial complexity and decide acceptance, so their scores are model-selection validation, not an independent final test. Formal block errors do not include inherited covariance. This experiment cannot establish absolute continuum accuracy; isolated orders cannot be constrained by overlaps. Line-injection checks test the merge transfer, not a refit of the continuum with injected lines. No production adoption. FITS TESTONLY=True, including candidates that fail a subsequent quality criterion.

Next gate: independently hold out entire overlap intervals, check continuum anchoring on high-SNR 83069, then split the two nights of 9103. Protect broad astrophysical lines, and assess correction stability before relaxing edge trims. Flat-based response requires a separate audit of the existing MAKEE correction; no second flat division has been applied here.
''')
