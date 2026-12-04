from pathlib import Path
import sys,json
import numpy as np
from astropy.io import fits
import reduction as b
sys.path.insert(0,str(b.SH/'hires_makee_recovery'));import arc_reidentify as ar
P=b.P
import time
results=[]
for science in json.loads((P/'science.json').read_text()):
 refid='02' if science['target'].startswith('DESIRES') else '01'
 ref=P/f'red_reference_{refid}_b2.fits'
 if not ref.exists():
  f,h=fits.getdata(f'/home/aguado/makee2018/ArcLineDataBase/adrd_3-{refid}.fits',header=True);out=f.reshape(len(f),-1,2).sum(2);x=np.arange(out.shape[1],dtype=float)
  for k in range(1,len(f)+1):
   w=ar.wave(h,k,2*x+.5);cf=np.polynomial.Polynomial.fit(x,w,7).convert().coef
   for tag,v in [('0',cf[:4]),('4',cf[4:])]:h[f'WV_{tag}_{k:02}']=' '.join(f'{z:.12E}' for z in v)
  clean=fits.Header()
  for key in h:
   if key.startswith('WV_'):clean[key]=h[key]
  fits.PrimaryHDU(out,clean).writeto(ref)
 work=P/'makee_work'/science['exposure']/'red_full'
 while not (work/'quality.json').exists():time.sleep(3)
 try:
  out=work.with_name('red_reidentified');q=ar.calibrate(work,ref,out,b.red.qa.quality,'red');q=json.loads((out/'quality.json').read_text());results.append(dict(exposure=science['exposure'],target=science['target'],**q));print('RECOVERED',science['exposure'],q['valid'],flush=True)
 except Exception as e:results.append(dict(exposure=science['exposure'],target=science['target'],error=str(e)));print('FAILED',science['exposure'],str(e),flush=True)
 (P/'red_results.json').write_text(json.dumps(results,indent=2))
