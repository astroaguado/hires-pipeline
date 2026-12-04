from pathlib import Path
import json,re,ast,shutil
R=Path('/home/aguado/Desktop/HIRES_definitivo/recovery_20261204');T=R/'reconstructed';E=R/'edit_history'
# Recover the original edge module using the exact historical transformations.
s=Path('/home/aguado/Desktop/desi/keck_2026B_bis/edge_extract.py').read_text()
s=s.replace('from campaign import R,SCI,wave',"def wave(h,k,nx):\n    return np.polynomial.polynomial.polyval(np.arange(nx,dtype=float),[float(z)for z in (h[f'WV_0_{k:02}']+' '+h[f'WV_4_{k:02}']).split()])")
s=s.replace('def run(s):',"def run(s, root):\n    R=Path(root)\n    if str(fits.getheader(s['file']).get('BINNING','')).replace(' ','') != '2,2':\n        raise ValueError('Direct-edge recipe currently validated for native 2x2 only')")
s=s.replace('var=np.maximum(im,0)/gain+(readnoise/gain)**2*(1+1/11)',"nbias=max(1,int(fits.getheader(masters/'master_bias_raw.fits').get('NCOMBINE',1)))\n    var=np.maximum(im,0)/gain+(readnoise/gain)**2*(1+1/nbias)")
s=s[:s.index("if __name__=='__main__':")];s=s.replace("w=R/'makee_work'/exp/('blue_calibrated' if s['setup']=='venus_1x1' else 'blue_full')","w=Path(s['blue_work']) if s.get('blue_work') else R/'makee_work'/exp/'blue_full'");s=s.replace('for rel in [-5,-4,-3,-2,-1,0,1,2]:',"for rel in s.get('relative_orders', [-5,-4,-3,-2,-1,0,1,2]):")
(T/'hires_makee_recovery/edge_extract.py').write_text(s)
text=(E/'0273_command.txt').read_text();s='''"""Stage experimental direct orders without changing native MAKEE orders."""
from pathlib import Path
import sys
import numpy as np
from astropy.io import fits
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import hires_handle_base as b

'''+text[text.index('def extras('):text.index('def main():')]
# Apply exact recovered staging patch.
raw=(E/'0311_patch.txt').read_text();patch=json.loads(re.search(r'apply_patch\(("(?:\\.|[^"\\])*")\)',raw).group(1));section=patch.split('*** Update File: ')[1].split('\n',1)[1].split('*** End Patch')[0]
for chunk in re.split(r'^@@[^\n]*\n',section,flags=re.M)[1:]:
 lines=[l for l in chunk.splitlines() if l and l[0] in ' +-'];old='\n'.join(l[1:] for l in lines if l[0] in ' -');new='\n'.join(l[1:] for l in lines if l[0] in ' +');assert old in s;s=s.replace(old,new,1)
(T/'hires_makee_recovery/staging.py').write_text(s)
# Restore physical binary and Fortran backups, never compile over original MAKEE.
old=Path('/home/aguado/Desktop/desi/keck_2025A/HIRES_sci_9103/reduction_from_raw_20260927');lib=T/'hires_makee_recovery';(lib/'source').mkdir(exist_ok=True);(lib/'bin').mkdir(exist_ok=True)
for name,src in [('makee_measured_trace',old/'direct_trace/makee_full_detector/makee_measured_trace'),('makee_edge',old/'rv_native_first/balmer_nlte/makee_edge'),('arc2obj',Path('/home/aguado/makee2018/bin/arc2obj'))]:
 if src.exists():shutil.copy2(src,lib/'bin'/name)
for name in ['eeu0.f','eeu2_measured.f','build_commands.json','measured_build_commands.json']:
 shutil.copy2(old/'direct_trace/makee_full_detector'/name,lib/'source'/name)
shutil.copy2(old/'rv_native_first/balmer_nlte/eeu2_edge.f',lib/'source/eeu2_edge.f')
shutil.copy2('/home/aguado/Desktop/HIRES_definitivo/scripts/workflows/campaign_20261031_redfix/orientation.py',lib/'orientation.py')
shutil.copy2('/home/aguado/Desktop/desi/keck_2025A/HIRES_sci_9103/hires_synple_catalog_seed.csv',T/'hires_synple_catalog_seed.csv')
for f in T.rglob('*.py'):ast.parse(f.read_text())
print('MAKEE edge extraction, staging, orientation, binaries and Fortran sources recovered.')
