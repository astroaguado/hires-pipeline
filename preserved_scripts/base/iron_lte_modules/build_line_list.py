import os
from pathlib import Path
import numpy as np,json
p=Path(os.environ.get('HIRES_ANALYSIS_DIR',Path(__file__).parent))
rows=json.loads((p/'iron_measurements_selected.json').read_text())
dt=np.dtype([('n','<i4'),('f','<f8',(10,)),('j','<i4',(7,)),('n2','<i4')])
a=np.memmap('/home/aguado/Desktop/desi/desi_candidates/synple/linelists/gfATO.19.11',dtype=dt,mode='r')
selected=[];out=[]
for r in rows:
 code=26.0 if r['species']=='feI' else 26.01
 ix=np.flatnonzero((abs(a['f'][:,0]*10-r['lambda_A'])<.04)&(abs(a['f'][:,1]-code)<.001))
 if not len(ix):continue
 score=abs(np.minimum(a['f'][ix,3],a['f'][ix,5])/8065.544005-r['ep_eV'])
 k=ix[np.argmin(score)]
 if min(score)>.03:continue
 b=np.array(a[k],dtype=dt);b['f'][0]=r['lambda_A']/10;b['f'][2]=r['loggf'];de=r['ep_eV']*8065.544005-min(b['f'][3],b['f'][5]);b['f'][3]+=de;b['f'][5]+=de
 selected.append(b);out.append(r)
arr=np.array(selected,dtype=dt);idx=np.argsort(arr['f'][:,0]);arr=arr[idx];out=[out[i] for i in idx]
sentinel=np.array([arr[0],arr[-1]],dtype=dt);sentinel['f'][:,0]=[350.,800.];sentinel['f'][:,2]=-99;arr=np.concatenate((sentinel[:1],arr,sentinel[1:]));arr.tofile(p/'iron_curated.11');(p/'iron_curated.00').write_text(f"{len(arr)}\n{arr['f'][0,0]}\n{arr['f'][-1,0]}\n")
(p/'iron_synthesis_lines.json').write_text(json.dumps(out,indent=2));print('matched',len(out))
