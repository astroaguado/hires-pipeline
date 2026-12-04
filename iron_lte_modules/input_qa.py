import json,hashlib
from pathlib import Path
import numpy as np
from astropy.io import fits
from element_synthesis import read_arms,SOURCE,p
OBJECT=json.loads((p/'analysis_config.json').read_text())['object']
rows=[]
for w,f,e in read_arms():
 for lo in np.arange(np.ceil(w.min()/100)*100,w.max()-50,100):
  q=(w>=lo)&(w<lo+50)&(f>.95)&(f<1.04)
  if q.sum()<50:continue
  # Only consecutive selected pixels contribute to empirical noise.
  ix=np.flatnonzero(q);left=ix[:-1][np.diff(ix)==1];d=f[left+1]-f[left];noise=1.4826*np.median(abs(d-np.median(d)))/np.sqrt(2)
  rows.append(dict(lambda_A=float(lo+25),formal_SNR=float(np.median(1/e[q])),adjacent_difference_SNR=float(1/noise),n=int(q.sum())))
manifest=dict(object=OBJECT,gaia_dr3=json.loads((p/'analysis_config.json').read_text()).get('gaia_dr3'),source=str(SOURCE),files={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in SOURCE.glob('*final_ccd*.fits')},resolution_nominal=37500,LTE=True,external_stellar_parameters_used=False,initial_seed=dict(Teff=5250,logg=2.5,FeH=-2),semiempirical_micro='Mashonkina et al. 2017, eq. 2',SNR=rows)
(p/'input_provenance.json').write_text(json.dumps(manifest,indent=2))
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(11,4));ax.plot([r['lambda_A'] for r in rows],[r['formal_SNR'] for r in rows],'.-',label='Formal inverse uncertainty');ax.plot([r['lambda_A'] for r in rows],[r['adjacent_difference_SNR'] for r in rows],'.-',label='Adjacent-pixel scatter (correlation sensitive)');ax.set(xlabel='Rest air wavelength (Å)',ylabel='S/N per pixel',title=OBJECT+' — input quality');ax.legend();fig.tight_layout();fig.savefig(p/'input_snr.png',dpi=150)
print('SNR medians',np.median([r['formal_SNR'] for r in rows]),np.median([r['adjacent_difference_SNR'] for r in rows]))
