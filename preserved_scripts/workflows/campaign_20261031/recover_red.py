from pathlib import Path
import sys,json
import numpy as np
from astropy.io import fits
import reduction as b
sys.path.insert(0,str(b.SH/'hires_makee_recovery'));import arc_reidentify as ar
P=b.P
ref=P/'red_reference_b2.fits'
if not ref.exists():
 f,h=fits.getdata('/home/aguado/makee2018/ArcLineDataBase/adrd_3-02.fits',header=True);out=f.reshape(len(f),-1,2).sum(2);x=np.arange(out.shape[1],dtype=float)
 for k in range(1,len(f)+1):
  w=ar.wave(h,k,2*x+.5);cf=np.polynomial.Polynomial.fit(x,w,7).convert().coef
  for tag,v in [('0',cf[:4]),('4',cf[4:])]:h[f'WV_{tag}_{k:02}']=' '.join(f'{z:.12E}' for z in v)
 clean=fits.Header()
 for key in h:
  if key.startswith('WV_'):clean[key]=h[key]
 fits.PrimaryHDU(out,clean).writeto(ref)
work=P/'makee_work/HI.20261031.39813.28/red_full'
try:print(ar.calibrate(work,ref,work.with_name('red_reidentified'),b.red.qa.quality,'red'),flush=True)
except Exception as e:print(type(e).__name__,str(e),flush=True)
