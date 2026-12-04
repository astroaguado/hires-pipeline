from pathlib import Path
import sys,json,shutil
import numpy as np
from astropy.io import fits
sys.path.insert(0,'/home/aguado/Desktop/HIRES_keck_shared')
import hires_handle_base as h
import hires_postprocess as pp
obj=sys.argv[1]
root=Path('/home/aguado/Desktop/HIRES_definitivo/objects/DESI')/obj
src=root/'combined_b2x2_current'
out=root/'experiments/order_support_20261015'
out.mkdir(parents=True,exist_ok=True)
shutil.copytree(src/'reduction/pipeline_inputs',out/'pipeline_inputs',dirs_exist_ok=True)
rows=[]
for p in (out/'pipeline_inputs').glob('makee/*/fits/*Flux*'):
 paths={k:Path(str(p).replace('_Flux','_'+k)) for k in ['Flux','Err','Flat']}
 a={k:fits.getdata(v) for k,v in paths.items()}
 # Only entire exactly zero flux AND zero flat orders: never threshold on
 # positive science flux, never discard legitimate negative noisy samples.
 bad=np.all((a['Flux']==0)&(a['Flat']==0),axis=1)
 if not bad.any():continue
 rows.append(dict(exposure=p.name.split('_')[0],ccd=p.parent.parent.name,orders_zero_based=np.flatnonzero(bad).tolist(),pixels=int(bad.sum()*a['Flux'].shape[1])))
 for k,path in paths.items():
  with fits.open(path,mode='update') as hd:
   hd[0].data[bad]=np.nan
   hd[0].header.add_history('Masked whole placeholder orders: Flux and Flat identically zero; not measured signal.')
   hd[0].add_checksum()
cfg=json.loads((src/'config.json').read_text());cfg.update(base_path=str(out/'pipeline_inputs'),output_dir=str(out/'processed'))
cfg['rv_strategy_note']+=' Experimental rerun: identically zero Flux+Flat placeholder orders masked before RV/coadd.'
(out/'config.json').write_text(json.dumps(cfg,indent=2));(out/'masked_orders.json').write_text(json.dumps(rows,indent=2))
print('MASKED',rows,flush=True)
h.main(cfg)
pp.main(out/'processed',out/'processed',method='frozen_overlap')
for p in (out/'processed').glob('*final*.fits'):
 with fits.open(p,mode='update') as hd:hd[0].header['TESTONLY']=True;hd[0].add_checksum()
print('COMPLETE',obj,flush=True)
