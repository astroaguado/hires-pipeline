"""Read-only trace-linked detector cutouts using the existing MAKEE mapping."""
import base64,io,json
from pathlib import Path
import numpy as np
from astropy.io import fits
import review

def inspect(a,obj,ccd,order,p,exposure,wavelength):
 import rv_interactive,hires_trace_plots as tp
 from trace_geometry import final_trace_coefficients
 import matplotlib;matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 d=a.get(obj,ccd);folder=d['src'].parent/'detector_traces';records=[]
 for path in folder.glob('*.json'):
  data=json.loads(path.read_text())
  if isinstance(data,list):records.extend(data)
 rec=next((r for r in records if r.get('exposure')==exposure and r.get('ccd')==f'ccd{ccd}'),None)
 if not rec or rec.get('status')!='complete':return dict(available=False,message=(rec or {}).get('reason','No validated trace record for this exposure/CCD'))
 result=dict(available=True,sources=rec,message='Existing full detector trace map.')
 if Path(rec['png']).exists():result['overview']='data:image/png;base64,'+base64.b64encode(Path(rec['png']).read_bytes()).decode()
 try:
  wavelength=float(wavelength)
  if not np.isfinite(wavelength):raise ValueError('Choose a finite wavelength')
  con=review.contributions(a,obj,ccd,order,p);source_order=next(x['source_order']-1 for x in con['metadata'] if x['exposure']==exposure)
  src=rv_interactive.active(a,obj,ccd,review.load(a,obj,ccd));arm=src['arm'];q=src['rest'][exposure][arm];wave=q['wave'][source_order];valid=np.isfinite(wave+q['flux'][source_order])
  if not valid.any() or not wave[valid].min()<=wavelength<=wave[valid].max():raise ValueError('Requested wavelength is outside this exposure-order')
  index=int(np.nanargmin(abs(wave-wavelength)));raw_index=index-int(q.get('applied_shift',0));unshifted=review.load(a,obj,ccd)['unshifted'][exposure][arm]
  if not 0<=raw_index<unshifted['wave'].shape[1]:raise ValueError('Requested pixel lies beyond the native exposure')
  vacuum=unshifted['wave'][source_order,raw_index];work=Path(rec['work']);native=next(work.glob(f'Flux-*_{ccd}.fits'));nf,nh=fits.getdata(native,header=True);nw=np.array([tp.wavelength(nh,k+1,nf.shape[1]) for k in range(len(nf))]);source_mid=np.nanmedian(unshifted['wave'][source_order]);k=int(np.nanargmin(abs(np.nanmedian(nw,axis=1)-source_mid)))
  if abs(np.nanmedian(nw[k])-source_mid)>1:raise ValueError('No validated native trace match for this rescued order; inspect full map')
  raw=Path(rec['raw']);image=tp.corrected(raw,ccd);bias=work/'bias.fits'
  if not bias.exists():bias=raw.parent/'bias.fits'
  if bias.exists():image=image-tp.corrected(bias,ccd)
  xmap,yoff=tp.makee_detector_mapping(nh,fits.getheader(raw,ccd));coeff,missing=final_trace_coefficients(work,len(nf));x=np.arange(nf.shape[1]);y=np.polynomial.polynomial.polyval(x-1024,coeff[k])+yoff;j=int(np.nanargmin(abs(nw[k]-vacuum)));xc=float(xmap[j]);yc=float(y[j]);ny,nx=image.shape
  if not 0<=xc<nx or not 0<=yc<ny:raise ValueError('Trace location is outside detector')
  left,right=max(0,int(xc)-90),min(nx,int(xc)+91);bottom,top=max(0,int(yc)-25),min(ny,int(yc)+26);cut=image[bottom:top,left:right];finite=cut[np.isfinite(cut)];scale=max(1.,np.std(finite[finite<=np.median(finite)]));display=np.arcsinh(cut/scale);vmin,vmax=np.nanpercentile(display,[2,99.5])
  fig,axes=plt.subplots(2,1,figsize=(11,6),gridspec_kw={'height_ratios':[2,1]});axes[0].imshow(display,origin='lower',aspect='auto',extent=[left-.5,right-.5,bottom-.5,top-.5],cmap='gray',vmin=vmin,vmax=vmax,interpolation='nearest');g=(xmap>=left)&(xmap<right);axes[0].plot(xmap[g],y[g],color='#ef9b34',lw=1);axes[0].axvline(xc,color='#2c9be2',lw=.8);axes[0].set(xlabel='Dispersion pixel',ylabel='Spatial pixel',title=f'{exposure} · CCD{ccd} · input order {source_order+1} · {wavelength:.3f} Å'+(' · predicted trace' if k+1 in missing else ''))
  use=np.isfinite(wave)&(abs(wave-wavelength)<3);axes[1].plot(wave[use],q['flux'][source_order,use],lw=.7,color='#263d50');axes[1].axvline(wavelength,color='#2c9be2',lw=.8);axes[1].set(xlabel='Rest air wavelength (Å)',ylabel='Extracted flux');fig.tight_layout();buf=io.BytesIO();fig.savefig(buf,format='png',dpi=120);plt.close(fig);result['cutout']='data:image/png;base64,'+base64.b64encode(buf.getvalue()).decode();result['message']='Read-only detector cutout and extraction. Orange: trace; blue: requested wavelength. Display uses asinh stretch; no data or extraction changes.';result['pixel']=dict(x=xc,y=yc,source_order=source_order+1,native_order=k+1)
 except (ValueError,StopIteration,OSError,KeyError,IndexError) as exc:result['message']='Full trace map available; local cutout unavailable: '+str(exc)
 return result
