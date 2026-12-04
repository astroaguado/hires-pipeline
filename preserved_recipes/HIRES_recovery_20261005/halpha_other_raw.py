"""Green-arm recovery for remaining local-calibration cases outside the 2025 batch."""
from pathlib import Path
import json,tarfile,shutil,sys,concurrent.futures
import numpy as np
from astropy.io import fits
import reduce_campaigns as red
ROOT=Path(__file__).resolve().parent;R=ROOT/'halpha_raw_only';R.mkdir(exist_ok=True);A=ROOT.parent/'HIRES_coverage_audit_20261005';red.R=R

def prepare():
 rows=json.loads((A/'raw.json').read_text());cals=json.loads((A/'shared_calibrations.json').read_text())
 todo=[]
 for night,targets in [('2026-03-10',['54243','ye_56704']),('2026-01-12',['ye_06400','ye_37760'])]:
  science=[x for x in rows if x.get('date')==night and x.get('obstype')=='Object']
  selected={x['id']:x for x in science if x['target']in targets}
  donor=max(science,key=lambda x:x.get('exptime')or 0)['path']
  for x in selected.values():todo.append(dict(exposure=x['id'].removesuffix('.fits'),target=x['target'],night=night,file=x['path'],donor=donor))
  for typ,name in [('Bias','bias'),('Line','arc'),('IntFlat','flat')]:
   out=R/'masters'/night/f'master_{name}_raw.fits';out.parent.mkdir(parents=True,exist_ok=True)
   if out.exists():continue
   records=[x for x in cals if x.get('date')==night and x.get('obstype')==typ and abs(x.get('ech',0)-.073)<.002]
   unique={x['id']:x for x in records};ps=[]
   for x in unique.values():
    archive,member=x['path'].split('::');p=R/'calibration_raw'/night/Path(member).name;p.parent.mkdir(parents=True,exist_ok=True)
    if not p.exists():
     with tarfile.open(archive)as t,p.open('wb')as f:shutil.copyfileobj(t.extractfile(member),f)
    ps.append(p)
   with fits.open(ps[0])as h:master=fits.HDUList([z.copy()for z in h])
   for c in [1,2,3]:master[c].data=np.rint(np.median(np.array([fits.getdata(p,c)for p in ps],dtype=np.float32),axis=0)).astype('uint16')
   master[0].header['NCOMBINE']=len(ps);master.writeto(out);(out.parent/f'{name}_members.json').write_text(json.dumps(list(unique.values()),indent=2));print('MASTER',night,name,len(ps),flush=True)
 (R/'science.json').write_text(json.dumps(todo,indent=2));return todo

def work(s):
 q=red.run(s,'green')
 if q.get('valid'):red.run(s,'green',edge=True)
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(max_workers=2)as pool:list(pool.map(work,prepare()))
