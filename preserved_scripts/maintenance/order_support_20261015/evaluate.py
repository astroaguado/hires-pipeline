from pathlib import Path
import json,shutil
import numpy as np
from astropy.io import fits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path('/home/aguado/Desktop/HIRES_definitivo/objects/DESI')
for obj in ['10350','47925']:
 out=root/obj/'experiments/order_support_20261015';newdir=out/'processed';old=root/obj/'combined_b2x2_current/processed'
 if len(list(newdir.glob('*final_ccd*.fits')))!=3:continue
 fig,axs=plt.subplots(4,1,figsize=(16,12));rows=[]
 for c,ax in zip(range(1,4),axs):
  a=fits.getdata(old/f'{obj}final_ccd{c}.fits',1);b=fits.getdata(newdir/f'{obj}final_ccd{c}.fits',1)
  for t,label,color in [(a,'Before: placeholder orders counted','0.6'),(b,'After: placeholder orders masked','tab:blue')]:
   ax.plot(t['WAVE'],t['FLUX'],lw=.4,label=label,color=color)
  ax.set(title=f'{obj} CCD{c}',xlabel='Rest air wavelength (Å)',ylabel='Normalized flux',ylim=(-.05,1.5));ax.legend(fontsize=8)
  row={'ccd':c}
  for t,name in [(a,'before'),(b,'after')]:
   g=np.isfinite(t['FLUX'])&np.isfinite(t['ERR'])&(t['ERR']>0)
   row[name]={'valid_min_A':float(t['WAVE'][g].min()),'valid_max_A':float(t['WAVE'][g].max()),'exact_zero_pixels':int((g&(t['FLUX']==0)).sum())}
   if c==1:
    m=g&(t['WAVE']>4980)&(t['WAVE']<5070)
    row[name]['edge_flux_percentiles']=np.percentile(t['FLUX'][m],[5,50,95]).tolist()
    axs[3].plot(t['WAVE'][m],t['FLUX'][m],lw=.7,label=name,color='0.6' if name=='before' else 'tab:blue')
  rows.append(row)
 axs[3].set(title='CCD1 red edge',xlabel='Rest air wavelength (Å)',ylabel='Normalized flux',ylim=(-.1,2));axs[3].legend()
 fig.tight_layout();fig.savefig(out/'comparison_all_ccds.png',dpi=150);plt.close(fig)
 prov=json.loads((newdir/'postprocess_provenance.json').read_text())
 report={'object':obj,'ccds':rows,'max_line_area_bias':max(x['max_line_area_bias'] for x in prov['products'])}
 (out/'validation.json').write_text(json.dumps(report,indent=2));print(json.dumps(report))
 shutil.copy2('/tmp/support'+obj+'.log',out/'run.log')
 (out/'README.md').write_text('''# Order support experiment: zero-filled extraction orders

The previous mixed-binning combination counted whole zero-filled Flux/Flat orders with positive errors as measured flux. These are placeholders, not faint measurements. Only entire jointly zero rows are masked; valid negative and zero science samples with real flat support are retained. No continuum tuning or cosmetic smoothing was used to remove the resulting defect.

The copied inputs and masked_orders.json document every exclusion. Handle and frozen_overlap postprocessing were rerun. Current production and the previous combined branch are unchanged. FITS are TESTONLY. See comparison_all_ccds.png and validation.json; merged_features retains the original plot design.

A matching guard is now implemented in hires_handle_base.load_all_spectra for future runs, with a regression test that protects real negative/zero science samples. This experiment ran with explicitly masked copies of the same inputs.

Research:
- https://astronomy.swin.edu.au/~mmurphy/UVES_popler/index.html : clean invalid/defective orders, rescale orders, then refine continuum; UVES_popler is an independent postprocessing program, not the ESO pipeline itself.
- https://ftp.eso.org/pub/dfs/pipelines/uves/flames-uves-pipeline-manual-5.0.pdf section 11.1.18: rebin spectrum, variance and bad-pixel mask, then inverse-variance combine good pixels.
- https://www.eso.org/sci/software/esomidas/doc/user/98NOV/volb/node168.html : historical MIDAS merges blaze-corrected orders with opposing ramps. A weight ramp cannot restore invalid input flux or a failed continuum.

Next remaining issue: after removal of false support, evaluate the individual-order continua where real overlaps still disagree. Use smooth, constrained relative corrections on genuine common support, with broad stellar/telluric bands protected; do not extrapolate an overlap correction across unsupported edges. Current line-area tests test the resampling, not continuum accuracy or the full extraction.
''')
