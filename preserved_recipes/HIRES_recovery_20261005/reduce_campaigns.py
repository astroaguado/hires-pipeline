"""Night/setup-specific raw reductions. Original data and results are read-only."""
from pathlib import Path
import json,os,gzip,shutil,subprocess,concurrent.futures,importlib.util,tarfile,sys
import numpy as np
from astropy.io import fits
R=Path(__file__).resolve().parent;A=R.parent/'HIRES_coverage_audit_20261005';OLD=R.parent/'keck_2025A/HIRES_sci_9103/reduction_from_raw_20260927'
sp=importlib.util.spec_from_file_location('quality_tools',R.parent/'keck_2026B/helpers/reduce_20260918.py');qa=importlib.util.module_from_spec(sp);sp.loader.exec_module(qa)
SHARED=R.parent.parent/'HIRES_keck_shared/hires_makee_recovery';BLUE=SHARED/'bin/makee_measured_trace';EDGE=SHARED/'bin/makee_edge';STD=Path('/home/aguado/makee2018/bin/makee')

def prepare():
 rows=json.loads((A/'raw.json').read_text())+json.loads((A/'extra_raw.json').read_text());sc={}
 for x in rows:
  if x.get('date') not in ['2025-05-02','2025-05-03','2025-05-19','2025-11-11'] or x.get('obstype')!='Object' or str(x.get('binning')).replace(' ','')!='2,2':continue
  p=Path(x['path'])
  with fits.open(p) as h:
   if len(h)<4 or h[1].data is None or h[1].data.ndim!=2:continue
   hdr=h[0].header;exp=str(hdr.get('KOAID','')).removesuffix('.fits')
   if not exp:continue
  sc.setdefault(exp,dict(exposure=exp,target=x['target'],night=x['date'],file=str(p)))
 # Same-night masters reuse May 2/3. May19 archive is only read/extracted here.
 for night in ['2025-05-02','2025-05-03','2025-05-19','2025-11-11']:
  dst=R/'masters'/night;dst.mkdir(parents=True,exist_ok=True)
  if night in ['2025-05-02','2025-05-03']:
   for name in ['bias','flat','arc']:
    p=dst/f'master_{name}_raw.fits'
    if not p.exists():p.symlink_to(OLD/'masters'/night/p.name)
   continue
  cal=[]
  if night=='2025-05-19':
   records=[x for x in json.loads((A/'shared_calibrations.json').read_text()) if x.get('date')==night and x.get('obstype')in ['Bias','Line','IntFlat'] and str(x.get('binning')).replace(' ','')=='2,2']
   for x in records:
    archive,member=x['path'].split('::');p=R/'calibration_raw'/night/Path(member).name;p.parent.mkdir(parents=True,exist_ok=True)
    if not p.exists():
     with tarfile.open(archive) as t,p.open('wb') as f:shutil.copyfileobj(t.extractfile(member),f)
    cal.append(dict(x,path=str(p)))
  else:cal=[x for x in rows if x.get('date')==night and x.get('obstype')in ['Bias','Line','IntFlat'] and str(x.get('binning')).replace(' ','')=='2,2']
  for typ,name in [('Bias','bias'),('IntFlat','flat'),('Line','arc')]:
   unique={x.get('id') or Path(x['path']).name:x for x in cal if x['obstype']==typ};ps=[Path(x['path']) for x in unique.values()];out=dst/f'master_{name}_raw.fits'
   if out.exists():continue
   assert ps,(night,name)
   with fits.open(ps[0]) as h:master=fits.HDUList([z.copy() for z in h])
   for c in [1,2,3]:
    stack=np.array([fits.getdata(p,c) for p in ps],dtype=np.float32);master[c].data=np.rint(np.median(stack,axis=0)).astype('uint16')
   master[0].header['NCOMBINE']=len(ps);master[0].header.add_history('Night-specific median, original raw geometry and overscan retained.');master.writeto(out)
   (dst/f'master_{name}_members.json').write_text(json.dumps(list(unique.values()),indent=2));print('MASTER',night,name,len(ps),flush=True)
 donors={n:next((v['file'] for v in sc.values() if v['night']==n and v['target']=='standard1'),None) for n in set(v['night']for v in sc.values())}
 donors['2025-05-03']=donors['2025-05-02']
 donors['2025-05-19']=next(v['file']for v in sc.values()if v['night']=='2025-05-19')
 todo=[v for v in sc.values() if v['target']not in ['032981471529103','standard1']]
 for v in todo:v['donor']=donors[v['night']]
 (R/'science.json').write_text(json.dumps(todo,indent=2));(R/'donors.json').write_text(json.dumps(donors,indent=2));print('SCIENCE',len(todo),flush=True)
 return todo

def run(s,arm,edge=False):
 recipe = arm+'_edge' if edge else arm+'_full'
 if arm=='blue' and s['night']in ['2025-11-11','2025-05-19']:recipe='blue_maytrace_full'
 w=R/'makee_work'/s['exposure']/recipe;w.mkdir(parents=True,exist_ok=True)
 if (w/'quality.json').exists():return json.loads((w/'quality.json').read_text())
 donor=s['donor']
 if arm=='blue' and s['night']in ['2025-11-11','2025-05-19']:donor=json.loads((R/'donors.json').read_text())['2025-05-02']
 for name,src in [('obj',s['file']),('star',donor)]:qa.copy_raw(Path(src),w/(name+'.fits'))
 for name in ['flat','bias','arc']:
  p=w/(name+'.fits')
  if not p.exists():p.symlink_to(R/'masters'/s['night']/f'master_{name}_raw.fits')
 binary=BLUE if arm=='blue' else STD
 if edge:
  src=w.parent/'green_full';xc=1024.;a=np.loadtxt(next(src.glob('trace*.dat')),skiprows=1);last=int(a[:,0].max());ks=np.arange(last-4,last+1);co=[]
  for k in ks:
   z=a[a[:,0]==k];co.append(np.polynomial.polynomial.polyfit(z[:,2]-xc,z[:,4],3))
  model=np.polynomial.polynomial.polyfit(ks-last,co,2);extra=np.polynomial.polynomial.polyval(1,model)
  (w/'measured_trace.dat').write_text('1\n'+' '.join(map(str,[*extra,.2]))+'\n');binary=EDGE
 elif arm=='blue':(w/'measured_trace.dat').write_text('0\n')
 cmd=[str(binary),'obj.fits','star.fits','flat.fits','arc.fits','bias=bias.fits',f'ccd={arm}',f"object={s['target']}"]
 if arm=='blue':cmd+=['mode=2','BlueOrders=35']
 (w/'command.json').write_text(json.dumps(cmd,indent=2));print('START',s['exposure'],w.name,flush=True)
 with (w/'makee.log').open('w') as log:p=subprocess.run(cmd,cwd=w,env={**os.environ,'MAKEE_DIR':'/home/aguado/makee2018'},stdout=log,stderr=subprocess.STDOUT)
 q=qa.quality(w,arm);q.update(returncode=p.returncode,exposure=s['exposure'],arm=arm,edge=edge);(w/'quality.json').write_text(json.dumps(q,indent=2));print('DONE',s['exposure'],w.name,q.get('valid'),q.get('shape'),flush=True);return q

def worker(s):
 result=[]
 for arm in ['blue','green','red']:
  q=run(s,arm);result.append(q)
  if arm=='green'and q.get('valid'):
   try:result.append(run(s,arm,edge=True))
   except Exception as e:result.append(dict(exposure=s['exposure'],arm='green_edge',error=str(e)))
 return result
if __name__=='__main__':
 todo=prepare()
 if len(sys.argv)>1 and sys.argv[1]=='trial':todo=[next(s for s in todo if s['night']=='2025-05-02'),next(s for s in todo if s['night']in ['2025-11-11','2025-05-19'])]
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:results=list(pool.map(worker,todo))
 (R/'makee_results.json').write_text(json.dumps(results,indent=2))
