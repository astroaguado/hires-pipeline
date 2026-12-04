"""Full active-detector maps using original MAKEE traces and crop coordinates."""
from pathlib import Path
import json,sys,re
import numpy as np
from astropy.io import fits
import matplotlib.pyplot as plt
sys.path.insert(0,str(Path(__file__).parent/'hires_makee_recovery'))
from edge_extract import corrected,makee_detector_mapping

ARMS={'ccd1':'blue','ccd2':'green','ccd3':'red'}

def raw_frame(work,ccd):
 for p in [work/'obj.fits',work.parent/(ARMS[ccd]+'_full')/'obj.fits']:
  if p.exists():return p
 return work/'obj.fits'

def wavelength(h,k,n):
 return np.polynomial.polynomial.polyval(np.arange(n),[float(v)for v in (h[f'WV_0_{k:02}']+' '+h[f'WV_4_{k:02}']).split()])

def find_work(exp,ccd,source,config):
 explicit=config.get('trace_plot_sources',{}).get(exp,{}).get(ccd)
 if explicit:return [Path(explicit)]
 roots=[Path(x).expanduser()for x in config.get('trace_plot_roots',[])]
 desktop=Path(__file__).resolve().parent.parent
 roots += [desktop/'HIRES_definitivo/.support/campaigns',desktop/'HIRES_definitivo/objects/J0815+4729/reduction_support',*sorted((desktop/'desi').glob('*'))]
 roots += list(source.resolve().parents)[:7]
 paths=[]
 for root in roots:
  for p in sorted((root/'makee_work'/exp).glob(ARMS[ccd]+'*')):
   if p not in paths and raw_frame(p,ccd).exists()and list(p.glob('trace-*.dat'))and list(p.glob('Flux-*.fits')):paths.append(p)
 return paths

def trace_coefficients(tab,norders,log_text):
 # MAKEE may merge left/right detections but save only one trace table.
 # Recover the final spatial indexing from the fitted midpoint centers in its log.
 centers=[]
 if log_text:
  for value in sorted(float(v)for v in re.findall(r'CRow=\s*([-+0-9.]+)',log_text)):
   if not centers or value-centers[-1]>2:centers.append(value)
 known={}
 for tk in np.unique(tab[:,0]).astype(int):
  z=tab[tab[:,0]==tk]
  if len(z)>=4:known[tk]=np.polynomial.polynomial.polyfit(z[:,2]-1024,z[:,4],3)
 if len(known)<norders and len(centers)==norders:
  mapped={}
  for tk,cf in known.items():
   nk=int(np.argmin(abs(np.array(centers)-cf[0])))+1
   if abs(centers[nk-1]-cf[0])<2:mapped[nk]=cf
  if len(mapped)==len(known):known=mapped
 else:centers=[]
 return known,centers

def render(work,ccd,source,output,exp,label,edge_roots=()):
 c=int(ccd[-1]);f,fh=fits.getdata(source,header=True);nw=f.shape[1];inputwaves=np.array([wavelength(fh,k+1,nw)for k in range(len(f))]);native=next(work.glob(f'Flux-*_{c}.fits'));nf,nh=fits.getdata(native,header=True)
 raw=raw_frame(work,ccd);im=corrected(raw,c)
 bias=work/'bias.fits'
 if not bias.exists():bias=raw.parent/'bias.fits'
 if bias.exists():im-=corrected(bias,c)
 xmap,yoff=makee_detector_mapping(nh,fits.getheader(raw,c));tab=np.loadtxt(next(work.glob('trace-*.dat')),skiprows=1);x=np.arange(nf.shape[1]);traces=[];used=set();predicted=[]
 from trace_geometry import final_trace_coefficients
 final_co,missing_table=final_trace_coefficients(work,len(nf))
 known={i+1:cf for i,cf in enumerate(final_co)};centers=[]
 # Match physical orders by wavelength, not row number; staged extras change numbering.
 for k in range(1,len(nf)+1):
  wave=wavelength(nh,k,nf.shape[1]);dist=np.abs(np.nanmedian(inputwaves,axis=1)-np.nanmedian(wave));j=int(np.argmin(dist))
  if dist[j]>1.0:continue
  if k not in known:
   near=sorted(known,key=lambda v:abs(v-k))[:6]
   if len(near)<3:continue
   model=np.polynomial.polynomial.polyfit(np.array(near)-k,[known[v]for v in near],2);cf=model[0]
   if centers:cf[0]=centers[k-1]
   predicted.append(j+1)
  else:cf=known[k]
  if k in missing_table:predicted.append(j+1)
  y=np.polynomial.polynomial.polyval(x-1024,cf)+yoff
  traces.append((j+1,xmap,y,inputwaves[j],j+1 in predicted));used.add(j)
 # Direct-aperture blue coordinates are already in the full corrected detector frame.
 if c==1:
  for root in [Path(p)for p in edge_roots]+list(work.parents)[:4]:
   edge=root/'forced_edges'/exp/'blue_counts_lambda.fits'
   if not edge.exists():continue
   with fits.open(edge)as hd:
    for z in hd[1:]:
     wave=z.data['WAVE'];dist=np.abs(np.nanmedian(inputwaves,axis=1)-np.nanmedian(wave));j=int(np.argmin(dist))
     if j in used or dist[j]>1.:continue
     traces.append((j+1,np.arange(len(wave)),z.data['TRACE_Y'].copy(),inputwaves[j],True));used.add(j)
   break
 if not traces:raise ValueError('No wavelength-matched traces')
 fig,ax=plt.subplots(figsize=(14,12));ny,nx=im.shape
 ax.imshow(np.arcsinh(im/10),origin='lower',aspect='auto',extent=(-.5,nx-.5,-.5,ny-.5),cmap='gray',vmin=0,vmax=5,interpolation='nearest')
 for k,xx,y,wave,extra in sorted(traces):
  g=(y>=0)&(y<ny)&(xx>=0)&(xx<nx);ax.plot(xx,np.where(g,y,np.nan),color='#ffad33'if extra else'#40e0e8',lw=.7,ls='--'if extra else'-',alpha=.9)
  ix=np.flatnonzero(g)
  if len(ix):
   i=int(ix[min(90,len(ix)-1)]);ax.text(xx[i],y[i]+4,f'{k:02d}  {wave.min():.0f}–{wave.max():.0f} Å'+(' (pred.)'if k in predicted else''),color='#ffbd61'if extra else'#7ff8ff',fontsize=7,bbox=dict(facecolor='black',alpha=.6,pad=.7,edgecolor='none'))
 ax.set(xlim=(-.5,nx-.5),ylim=(-.5,ny-.5),xlabel='Dispersion pixel',ylabel='Spatial pixel',title=f'{label} · {ccd.upper()} · {len(traces)} traced orders\n{exp}')
 fig.tight_layout();output.parent.mkdir(parents=True,exist_ok=True)
 for ext in ['png','pdf']:fig.savefig(Path(str(output)+'.'+ext),dpi=180)
 plt.close(fig)
 return dict(work=str(work),raw=str(raw.resolve()),input=str(source),orders_plotted=len(traces),predicted_trace_orders=predicted,input_orders=len(f),unmapped_orders=[j+1 for j in range(len(f))if j not in used],png=str(Path(str(output)+'.png')),pdf=str(Path(str(output)+'.pdf')))

def generate(tree,config,label):
 out=Path(config['output_dir']).expanduser()/'detector_traces';out.mkdir(parents=True,exist_ok=True);report=[]
 for date,ccds in tree.items():
  for ccd,exps in ccds.items():
   for exposure,info in exps.items():
    source=info['files'].get('Flux')
    if source is None:continue
    exp=exposure.rsplit('_',1)[0];rec=dict(exposure=exp,ccd=ccd);candidates=find_work(exp,ccd,source,config)
    # Prefer the solution matching the greatest number of staged wavelength rows.
    ih=fits.getheader(source);iw=np.array([np.median(wavelength(ih,k+1,ih['NAXIS1']))for k in range(ih['NAXIS2'])])
    def rank(p):
     try:
      h=fits.getheader(next(p.glob(f'Flux-*_{ccd[-1]}.fits')));ww=np.array([np.median(wavelength(h,k+1,h['NAXIS1']))for k in range(h['NAXIS2'])]);return int((np.min(abs(iw[:,None]-ww),axis=1)<1.).sum())
     except Exception:return -1
    for work in sorted(candidates,key=rank,reverse=True):
     try:
      rec.update(render(work,ccd,source,out/f'{label}_{exp}_{ccd}_all_traces',exp,label,config.get('trace_plot_roots',[])),status='complete');break
     except Exception as e:rec['reason']=str(e)
    if rec.get('status')!='complete':rec.update(status='unavailable',reason=rec.get('reason','Original raw frame / MAKEE trace table not found'));print(f'[WARNING] Detector trace plot {exp} {ccd}: {rec["reason"]}')
    report.append(rec)
 (out/'manifest.json').write_text(json.dumps(report,indent=2));return report
