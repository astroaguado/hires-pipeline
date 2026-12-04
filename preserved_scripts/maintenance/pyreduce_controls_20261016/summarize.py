from pathlib import Path
import json,shutil
from astropy.io import fits
root=Path('/home/aguado/Desktop/HIRES_definitivo/objects/DESI');research=Path(__file__).with_name('RESEARCH.md')
for obj in ['DESI_83069','9103']:
 setup=next((root/obj).glob('setup*'))
 for branch in ['pyreduce_continuum_20261016','pyreduce_scaled_20261016','pyreduce_fitmask_20261016']:
  out=setup/'experiments'/branch
  if not out.exists():continue
  shutil.copy2(research,out/'RESEARCH.md')
  rows=json.loads((out/'report.json').read_text()) if (out/'report.json').exists() else []
  text='# PyReduce continuum experiment — NOT ADOPTED\n\nOriginal PyReduce continuum routine, tested as a global residual correction after the legacy per-order normalization. This does not replace blaze calibration or correct relative order response. Research, source revision and adapter limitations in RESEARCH.md.\n\n'
  text+='Blue control fails absolute continuum plausibility: large broad corrections suppress the continuum in 83069. 9103 also retains the pre-existing 5.877% merge transfer failure. Small isolated-line injection biases do not override these failures. Green/red results remain diagnostic only. Production remains unchanged.\n\n'
  text+='| CCD | Residual continuum min–max | Largest tested refit EW bias | Merge area bias |\n|---|---|---|---|\n'
  for r in rows:
   bias=max((abs(x['refit_EW_bias']) for x in r['injections']),default=0)
   text+=f"| {r['ccd']} | {r['continuum_range'][0]:.4g}–{r['continuum_range'][-1]:.4g} | {100*bias:.4f}% | {100*r['max_merge_line_bias']:.3f}% |\n"
  if len(rows)<3:text+='\nIncomplete/rejected branch; no complete three-arm result.\n'
  (out/'README.md').write_text(text)
  for p in out.glob('*final*.fits'):
   with fits.open(p,mode='update') as h:
    h[0].header['TESTONLY']=True;h[0].header['QASTATUS']='NOT_ADOPTED';h[0].header['QANOTE']='See README: continuum not validated; never substitute production';h[0].add_checksum()
