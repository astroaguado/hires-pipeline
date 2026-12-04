from pathlib import Path
import json,sys
import numpy as np
from astropy.io import fits
import reduction as b
sys.path.insert(0,str(b.SH/'hires_makee_recovery'));import arc_reidentify as ar
P=b.P;f1,h1=fits.getdata(P/'red_reference_01_b2.fits',header=True);f2,h2=fits.getdata(P/'red_reference_02_b2.fits',header=True);hdr=fits.Header();data=[]
for f,h in [(f1,h1),(f2,h2)]:
 for k,row in enumerate(f,1):
  data.append(np.pad(row,(0,2028-len(row))))
  for tag in ['0','4']:hdr[f'WV_{tag}_{len(data):02}']=h[f'WV_{tag}_{k:02}']
ref=P/'red_reference_union_b2.fits';fits.PrimaryHDU(np.array(data),hdr).writeto(ref,overwrite=True)
results=json.loads((P/'red_results.json').read_text())
for i,r in enumerate(results):
 if r.get('valid'):continue
 w=P/'makee_work'/r['exposure']/'red_full';out=w.with_name('red_union_reidentified')
 try:
  ar.calibrate(w,ref,out,b.red.qa.quality,'red');q=json.loads((out/'quality.json').read_text());results[i]=dict(exposure=r['exposure'],target=r['target'],**q);print('RECOVERED',r['exposure'],q['valid'],flush=True)
 except Exception as e:print('FAILED',r['exposure'],str(e),flush=True)
 (P/'red_results.json').write_text(json.dumps(results,indent=2))
