"""Stage experimental direct orders without changing native MAKEE orders."""
from pathlib import Path
import sys
import numpy as np
from astropy.io import fits
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import hires_handle_base as b

def extras(arrays,headers,path,w,relative_orders=(-1,0)):
 with fits.open(path)as h:xs=[z.data.copy()for z in h[1:]if z.header['RELROW']in relative_orders]
 if len(xs)!=len(relative_orders):raise ValueError('Missing requested experimental orders')
 nextra=len(xs)
 dn=fits.getdata(next(w.glob('DN-*.fits')));g=(abs(dn)>1)&(arrays['Flat']>0)&np.isfinite(arrays['Flux']);scale=float(np.median(arrays['Flux'][g]*arrays['Flat'][g]/dn[g]))
 flat=np.array([np.divide(z['FLAT_COUNTS_R4'],z['NPIX_R4'],out=np.full_like(z['NPIX_R4'],np.nan),where=z['NPIX_R4']>0)for z in xs]);net=np.array([z['NET_R4']for z in xs]);err=np.array([z['ERR_R4']for z in xs]);good=np.isfinite(flat)&(flat>0)
 add={'Flat':flat,'Flux':np.divide(net*scale,flat,out=np.full_like(net,np.nan),where=good),'Err':np.divide(err*scale,flat,out=np.full_like(err,np.nan),where=good)};old=headers['Flux'].copy();nx=arrays['Flux'].shape[1]
 for kind in arrays:
  h=headers[kind]
  for key in list(h):
   if key.startswith('WV_'):del h[key]
  for j in range(len(arrays[kind])):
   for tag in ['0','4']:h[f'WV_{tag}_{j+1+nextra:02}']=old[f'WV_{tag}_{j+1:02}']
  for j,z in enumerate(xs,1):
   cf=np.polynomial.Polynomial.fit(np.arange(nx),z['WAVE'],7).convert().coef
   assert np.max(abs(np.polynomial.polynomial.polyval(np.arange(nx),cf)-z['WAVE']))<1e-5
   h[f'WV_0_{j:02}']=' '.join(f'{v:.12E}'for v in cf[:4]);h[f'WV_4_{j:02}']=' '.join(f'{v:.12E}'for v in cf[4:])
  h['EDGEMETH']='BOX_R4';h['EDGEORD']=','.join(str(i)for i in sorted(set(range(1,nextra+1))|{int(v)+nextra for v in str(old.get('EDGEORD','')).split(',')if v.strip()}));h['EDGEWAVE']='GLOBAL_ARC';h['EDGESCL']=scale
  h.add_history(f'First {nextra} orders: experimental direct aperture; extrapolated same-night global arc. Negative counts retained.')
  arrays[kind]=np.concatenate([add[kind],arrays[kind]])
 return arrays,headers

def score(w):
 f,h=fits.getdata(next(w.glob('Flux-*.fits')),header=True);e=fits.getdata(next(w.glob('Err-*.fits')));wave=b.reconstruct_wavelength_makee(h,f);g=np.isfinite(f)&(e>0)
 return int((g&(wave>6550)&(wave<6580)).sum()),int(g.sum())

