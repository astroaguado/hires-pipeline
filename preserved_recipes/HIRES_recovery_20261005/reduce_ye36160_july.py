from pathlib import Path
import json,concurrent.futures
import numpy as np
from astropy.io import fits
import reduce_campaigns as red
ROOT=Path(__file__).resolve().parent;R=ROOT/'ye36160_july';R.mkdir(exist_ok=True);red.R=R
rows=json.loads((ROOT.parent/'HIRES_coverage_audit_20261005/raw.json').read_text())
for typ,name in [('Bias','bias'),('Line','arc'),('IntFlat','flat')]:
 cal=[x for x in rows if x.get('date')=='2026-07-23' and x.get('obstype')==typ and abs((x.get('ech')or 0)-.073)<.002 and str(x.get('binning')).replace(' ','')=='2,2'];cal=list({x['id']:x for x in cal}.values())
 out=R/'masters/2026-07-23'/f'master_{name}_raw.fits';out.parent.mkdir(parents=True,exist_ok=True)
 if out.exists():continue
 with fits.open(cal[0]['path'])as h:m=fits.HDUList([z.copy()for z in h])
 for c in [1,2,3]:m[c].data=np.rint(np.median(np.array([fits.getdata(x['path'],c)for x in cal],dtype=np.float32),axis=0)).astype('uint16')
 m[0].header['NCOMBINE']=len(cal);m.writeto(out);(out.parent/f'{name}_members.json').write_text(json.dumps(cal,indent=2))
old=next(x for x in rows if x.get('date')=='2026-07-23'and x.get('target')=='68767'and x.get('obstype')=='Object')
donor=next(x for x in rows if 'HI.20261004.20297.77' in x['path']and x.get('obstype')=='Object')
s=dict(exposure='HI.20260723.38107.99',target='ye_36160',night='2026-07-23',file=old['path'],donor=donor['path']);(R/'science.json').write_text(json.dumps([s],indent=2));red.worker(s)
