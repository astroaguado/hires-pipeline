"""Preserve measured Halpha orders lost by the new MAKEE edge extraction."""
from pathlib import Path
import json,sys,shutil,numpy as np
from astropy.io import fits
R=Path(__file__).resolve().parent;sys.path.insert(0,str(R.parent.parent/'HIRES_keck_shared'))
import hires_handle_base as b
import recover_existing
specs=[('77600_20250519','77600__77600_red','HI.20250519.24654.29'),('2505_20250503','2305843021238772505__2305843021238772505_red','HI.20250503.52089.95')]
for label,old,exp in specs:
 dst=R/'targets'/label;manifest=dst/'halpha_order_restoration.json'
 if manifest.exists():continue
 src=R.parent.parent/'HIRES_keck_shared/prueba_masiva/staged_inputs_all'/old/'makee/ccd2/fits'
 inp=dst/'pipeline_inputs/makee/ccd2/fits';backup=dst/'before_halpha_order_restoration';backup.mkdir(exist_ok=True)
 f,h=fits.getdata(src/f'{exp}_2_Flux.fits.gz',header=True);e=fits.getdata(src/f'{exp}_2_Err.fits.gz');w=b.reconstruct_wavelength_makee(h,f);good=np.isfinite(f)&(e>0)&(w>6561)&(w<6565);row=int(np.flatnonzero(good.any(axis=1))[0])
 new,nh=fits.getdata(inp/f'{exp}_2_Flux.fits',header=True);nw=b.reconstruct_wavelength_makee(nh,new);target=int(np.argmin(abs(np.median(nw,axis=1)-np.median(w[row]))))
 if abs(np.median(nw[target])-np.median(w[row]))>=5:target=len(new)
 assert new.shape[1]==f.shape[1]
 for kind in ['Flux','Err','Flat']:
  dest=inp/f'{exp}_2_{kind}.fits';shutil.copy2(dest,backup/dest.name)
  a,ah=fits.getdata(dest,header=True);olddata=fits.getdata(src/f'{exp}_2_{kind}.fits.gz');
  if target==len(a):a=np.concatenate([a,olddata[row:row+1]])
  else:a[target]=olddata[row]
  for tag in ['0','4']:ah[f'WV_{tag}_{target+1:02}']=h[f'WV_{tag}_{row+1:02}']
  ah['HARECOV']='OLD_INDIV';ah.add_history(f'Halpha row {target+1} restored from same exposure archived MAKEE row {row+1}.')
  fits.PrimaryHDU(a,header=ah).writeto(dest,overwrite=True)
 manifest.write_text(json.dumps(dict(exposure=exp,source=str(src),source_row=row+1,destination_row=target+1,reason='Retain real individual Halpha coverage; no duplicate exposure'),indent=2))
 if (dst/'complete.json').exists():shutil.move(dst/'complete.json',backup/'complete.json')
recover_existing.all_cases([dict(target=x[0],experiment=str(R/'targets'/x[0]))for x in specs])
