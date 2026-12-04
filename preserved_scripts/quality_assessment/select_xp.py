from pathlib import Path
import json,numpy as np
from astropy.io import fits
root=Path('/home/aguado/Desktop/HIRES_definitivo');rows=[]
for d in sorted((root/'objects/Gaia_XP_real').glob('*/setup*/processed')):
 arms={};sn={};lines=[]
 for f in d.glob('*final_ccd*.fits'):
  try:
   with fits.open(f) as h:a=h[1].data;w=np.array(a['WAVE']);y=np.array(a['FLUX']);e=np.array(a['ERR']);g=np.isfinite(w+y+e)&(e>0);arms[f.stem[-4:]]=(w[g],y[g],e[g]);q=g&(w>4200)&(w<5500);sn[f.stem[-4:]]=float(np.median(y[q]/e[q])) if q.sum() else None
  except Exception:continue
 for center in [4233.17,4508.29,4583.84,4923.93,5018.44,5169.03]:
  for w,y,e in arms.values():
   q=abs(w-center)<.25;s=(abs(w-center)>.4)&(abs(w-center)<1)
   if q.sum()>3 and s.sum()>6:
    cont=np.median(y[s]);depth=cont-np.min(y[q]);sign=depth/np.median(e[q]);lines.append(dict(wave=center,depth=float(depth),peak_sigma=float(sign)))
 score=sum(l['peak_sigma']>5 and l['depth']>.03 for l in lines);rows.append(dict(object=d.parents[1].name,setup=d.parent.name,path=str(d),snr=sn,FeII_candidates=lines,n_strong_FeII=score))
rows.sort(key=lambda r:(r['n_strong_FeII'],max([v or 0 for v in r['snr'].values()] or [0])),reverse=True)
(Path(__file__).parent/'xp_candidate_ranking.json').write_text(json.dumps(rows,indent=2))
for r in rows[:12]:print(r['object'],r['setup'],r['snr'],r['n_strong_FeII'])
