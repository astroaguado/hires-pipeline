"""Complete missed contiguous blue orders from measured native trace geometry.

Only near-fully-on-detector traces are offered to MAKEE. Partial/off-detector
orders remain the responsibility of the separately flagged aperture diagnostic.
The new arc must pass MAKEE wavelength calibration; a predicted trace alone is
not considered a successful extraction.
"""
from pathlib import Path
import json,os,subprocess
import numpy as np
from scipy.ndimage import median_filter
from scipy.optimize import curve_fit
from edge_extract import corrected
from astropy.io import fits

def complete(work,quality):
 work=Path(work);out=work.with_name('blue_completed');out.mkdir(exist_ok=True)
 if (out/'quality.json').exists():return out,json.loads((out/'quality.json').read_text())
 q=quality(work,'blue')
 if not q.get('valid'):return work,q
 f,h=fits.getdata(next(work.glob('Flux-*.fits')),header=True);nx=f.shape[1];x=np.arange(nx);a=np.loadtxt(next(work.glob('trace-*.dat')),skiprows=1);co=[]
 for k in range(1,9):
  z=a[a[:,0]==k];co.append(np.polynomial.polynomial.polyfit(z[:,2]-1024,z[:,4],3))
 model=np.polynomial.polynomial.polyfit(np.arange(1,9),co,2)
 # Spatial origin is unchanged for our full-blue DATASEC binary.
 ny=int(fits.getheader(work/'obj.fits',1)['NAXIS1'])
 import re
 sec=fits.getheader(work/'obj.fits',1)['DATASEC'];x1,x2,_,_=map(int,re.findall(r'\d+',sec));ny=x2-x1+1
 star=corrected(work/'star.fits')-corrected(work/'bias.fits')
 smooth=median_filter(star,size=(1,65))
 extra=[];diagnostics=[]
 for rel in range(0,-13,-1):
  cf=np.polynomial.polynomial.polyval(rel,model);mu=np.polynomial.polynomial.polyval(x-1024,cf);fraction=float(((mu>=12)&(mu<ny-12)).mean())
  accepted=fraction>=.97 and float(np.median(mu))>15
  diagnostics.append(dict(relative_order=rel,minimum_y=float(mu.min()),maximum_y=float(mu.max()),fraction_inside=fraction,accepted=accepted))
  if accepted:
   points=[]
   for xx in range(80,nx-80,64):
    guess=mu[xx];yy=np.arange(max(0,int(guess)-10),min(ny,int(guess)+11));val=smooth[yy,xx]
    noise=max(.1,float(1.4826*np.median(abs(val-np.median(val)))))
    def profile(y,amp,center,sigma,bg):return bg+amp*np.exp(-.5*((y-center)/sigma)**2)
    try:
     pars,cov=curve_fit(profile,yy,val,p0=[max(np.max(val)-np.median(val),.1),guess,1.5,np.median(val)],bounds=([0,guess-8,.6,-np.inf],[np.inf,guess+8,4.,np.inf]),maxfev=1000)
     residual=val-profile(yy,*pars);sigma_res=max(.08,float(np.std(residual)));significance=pars[0]/sigma_res
     if significance>4 and abs(pars[1]-guess)<7.5 and .65<pars[2]<3.8:points.append([xx,float(pars[1]-guess),float(significance)])
    except (ValueError,RuntimeError):pass
   adjustment=None
   if len(points)>=8:
    pt=np.array(points);good=np.ones(len(pt),bool)
    for _ in range(5):
     pc=np.polynomial.Polynomial.fit(pt[good,0]-1024,pt[good,1],2).convert();res=pt[:,1]-pc(pt[:,0]-1024);scale=1.4826*np.median(abs(res[good]-np.median(res[good])));g=abs(res)<max(.8,3*scale)
     if g.sum()<8:break
     good=g
    if good.sum()>=8 and np.std(res[good])<1.2 and np.ptp(pt[good,0])>.5*nx and np.max(abs(pc(x-1024)))<8:
     cf[:len(pc.coef)]+=pc.coef;adjustment=dict(points=int(good.sum()),rms_pixels=float(np.std(res[good])),correction_coefficients=pc.coef.tolist())
   diagnostics[-1]['centroid_measurements']=points;diagnostics[-1]['measured_refinement']=adjustment
   extra.append(cf)
 (out/'predicted_traces.json').write_text(json.dumps(dict(source=str(work),original_orders=len(f),candidates=diagnostics,added=len(extra)),indent=2))
 if not extra:return work,q
 for name in ['obj','star','bias','flat','arc']:
  dest=out/(name+'.fits')
  if not dest.exists():dest.symlink_to((work/(name+'.fits')).resolve())
 (out/'measured_trace.dat').write_text(str(len(extra))+'\n'+'\n'.join(' '.join(map(str,[*cf,.5]))for cf in extra)+'\n')
 cmd=[str(Path(__file__).parent/'bin/makee_measured_trace'),'obj.fits','star.fits','flat.fits','arc.fits','bias=bias.fits','ccd=blue','mode=2','BlueOrders=35',f"object={h.get('OBJECT','target')}"]
 (out/'command.json').write_text(json.dumps(cmd,indent=2))
 with (out/'makee.log').open('w')as log:p=subprocess.run(cmd,cwd=out,env={**os.environ,'MAKEE_DIR':'/home/aguado/makee2018'},stdout=log,stderr=subprocess.STDOUT)
 q=quality(out,'blue');q.update(returncode=p.returncode,trace_method='predicted from own measured traces, arc independently calibrated',predicted_added=len(extra));(out/'quality.json').write_text(json.dumps(q,indent=2));return out,q
