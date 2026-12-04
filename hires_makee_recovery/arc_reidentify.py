"""Identify a new ThAr extraction from a wavelength-tagged reference arc.

Reference initializes IDs only. Final wavelengths fit centroids of the new arc;
line residuals and alternating-line holdout are retained per order.
"""
from pathlib import Path
import json,shutil,os,subprocess
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter,gaussian_filter1d
from scipy.signal import correlate,correlation_lags,find_peaks
from scipy.optimize import curve_fit

def wave(h,k,x):return np.polynomial.polynomial.polyval(x,[float(v)for tag in ['0','4']for v in str(h.get(f'WV_{tag}_{k:02}','')).split()])
def feature(y):
 y=np.maximum(y-median_filter(y,51),0);pos=y[y>0];y=np.log1p(y/max(float(np.percentile(pos,30))if len(pos)else 1,1));y=gaussian_filter1d(y,1);y-=y.mean();return y/(np.linalg.norm(y)+1e-30)
def gauss(x,a,mu,s,b):return a*np.exp(-.5*((x-mu)/s)**2)+b

def calibrate(work,reference,out,quality,arm):
 work=Path(work);out=Path(out);out.mkdir(parents=True,exist_ok=True)
 if (out/'quality.json').exists()and json.loads((out/'quality.json').read_text()).get('valid'):return
 ref,rh=fits.getdata(reference,header=True);data=fits.getdata(next(work.glob('Arc-*.fits')));nx=data.shape[1];X=np.arange(nx,dtype=float)
 atlas=np.unique(np.loadtxt('/home/aguado/makee2018/ArcLineDataBase/ThAr.dat')[:,0]);lib=[feature(np.pad(y,(0,max(0,nx-len(y)))))[:nx]for y in ref]
 waves=[];details=[];ids=[]
 for j,y in enumerate(data):
  v=feature(y);matches=[]
  for k,f in enumerate(lib):
   cc=correlate(v,f,method='fft');lags=correlation_lags(len(v),len(f));g=abs(lags)<150;i=np.argmax(cc[g]);matches.append((float(cc[g][i]),k,int(lags[g][i])))
  matches.sort(reverse=True);best=None
  floor=median_filter(y,51);z=y-floor;noise=1.4826*np.median(abs(z-np.median(z)));peaks,_=find_peaks(z,prominence=max(30,noise*8),distance=5)
  xp=[]
  for p in peaks:
   if p<7 or p>=nx-7 or y[p]>64000:continue
   xx=np.arange(p-5,p+6,dtype=float)
   try:pars,_=curve_fit(gauss,xx,y[p-5:p+6],p0=[max(z[p],1),p,1.5,floor[p]],bounds=([0,p-2,.4,-np.inf],[np.inf,p+2,4.5,np.inf]),maxfev=500)
   except (RuntimeError,ValueError):continue
   if .55<pars[2]<4:xp.append(pars[1])
  xp=np.array(xp)
  for score,k,lag in matches[:4]:
   initial=wave(rh,k+1,X-lag)
   predicted=np.interp(xp,X,initial)
   # A legacy reference may carry an undocumented velocity zero point.
   # Infer a common offset from the new arc's line pattern before assigning IDs.
   offsets=np.linspace(-2.,2.,401);merits=[]
   for off in offsets:
    pp=predicted+off;jj=np.clip(np.searchsorted(atlas,pp),1,len(atlas)-1)
    delta=np.minimum(abs(atlas[jj]-pp),abs(atlas[jj-1]-pp))
    merits.append(float(np.exp(-.5*(delta/.06)**2).sum()))
   initial_offset=float(offsets[int(np.argmax(merits))]);initial=initial+initial_offset
   pred=np.interp(xp,X,initial);ii=np.clip(np.searchsorted(atlas,pred),1,len(atlas)-1);ii=np.where(abs(atlas[ii-1]-pred)<abs(atlas[ii]-pred),ii-1,ii);lam=atlas[ii];g=abs(lam-pred)<.25
   if g.sum()<8:
    print('candidate too few',arm,j+1,k+1,score,initial_offset,int(g.sum()),flush=True);continue
   # Robust initial identification rejects accidental nearest-atlas matches.
   indices=np.flatnonzero(g);rng=np.random.default_rng(61005+j);best_mask=g.copy();best_rank=(-1,0.)
   for trial in range(1200):
    sample=rng.choice(indices,4,replace=False)
    if np.ptp(xp[sample])<.5*nx:continue
    trialfit=np.polynomial.Polynomial.fit(xp[sample],(lam-pred)[sample],3,domain=[0,nx-1])
    if np.max(abs(trialfit(X)))>.8:continue
    rr=lam-pred-trialfit(xp);keep=g&(abs(rr)<.025)
    rank=(int(keep.sum()),-float(np.median(abs(rr[keep])))if keep.any()else -1.)
    if rank>best_rank:best_rank=rank;best_mask=keep
   g=best_mask
   for _ in range(7):
    if g.sum()<8:break
    poly=np.polynomial.Polynomial.fit(xp[g],(lam-pred)[g],3,domain=[0,nx-1]);res=lam-pred-poly(xp);sig=1.4826*np.median(abs(res[g]-np.median(res[g])));g=(abs(lam-pred)<.25)&(abs(res)<min(.04,max(.012,4*sig)))
   if g.sum()<8:
    print('candidate too few',arm,j+1,k+1,score,initial_offset,int(g.sum()),flush=True);continue
   inds=np.flatnonzero(g);train=inds[::2];test=inds[1::2];cv=np.polynomial.Polynomial.fit(xp[train],(lam-pred)[train],3,domain=[0,nx-1]);hold=float(np.sqrt(np.mean((lam[test]-pred[test]-cv(xp[test]))**2)));rms=float(np.sqrt(np.mean(res[g]**2)))
   fitwave=initial+poly(X)
   if rms>.03 or hold>.05 or not(np.diff(fitwave)>0).all():
    print('candidate residual',arm,j+1,k+1,score,initial_offset,int(g.sum()),rms,hold,flush=True);continue
   rec=dict(row=j+1,template_row=k+1,initial_offset_A=initial_offset,ccf=score,lag=lag,lines=int(g.sum()),rms_A=rms,holdout_rms_A=hold,wmin=float(fitwave.min()),wmax=float(fitwave.max()))
   rank=(score,g.sum(),-hold)
   if best is None or rank>best[0]:best=(rank,fitwave,rec,xp.copy(),lam.copy(),res.copy(),g.copy())
  if best is None:
   (out/'failed_order.json').write_text(json.dumps(dict(row=j+1,matches=matches[:4],peaks=len(xp)),indent=2));raise RuntimeError(f'{arm} row {j+1}: no validated arc identification')
  _,w,rec,xp,lam,res,g=best;waves.append(w);details.append(rec)
  # MAKEE .ids format: index,row,pixel,lambda,width,weight. Used by edge global model.
  ids.extend([[len(ids)+i+1,j+1,float(x),float(l),1.,1.]for i,(x,l)in enumerate(zip(xp[g],lam[g]))]);print(arm,rec,flush=True)
 for pattern in ['Flux-*.fits','Var-*.fits','Flat-*.fits','Sky-*.fits','DN-*.fits','Arc-*.fits','trace*.dat']:
  for p in work.glob(pattern):shutil.copy2(p,out/p.name)
 arc=next(out.glob('Arc-*.fits'))
 with fits.open(arc,mode='update')as h:
  for k,w in enumerate(waves,1):
   cf=np.polynomial.Polynomial.fit(X,w,7).convert().coef
   h[0].header[f'WV_0_{k:02}']=''.join(f'{v:17.9E}'for v in cf[:4]);h[0].header[f'WV_4_{k:02}']=''.join(f'{v:17.9E}'for v in cf[4:])
  h[0].header['WAVECAL']='THAR_REFIT'
 flux=next(out.glob('Flux-*.fits'));cmd=[str(Path(__file__).with_name('bin')/'arc2obj'),arc.name,flux.name,'-var']
 with (out/'arc2obj.log').open('w')as log:p=subprocess.run(cmd,cwd=out,env={**os.environ,'MAKEE_DIR':'/home/aguado/makee2018'},stdout=log,stderr=subprocess.STDOUT)
 np.savetxt(out/arc.with_suffix('.ids').name,np.array(ids));(out/'arc_validation.json').write_text(json.dumps(dict(reference=str(reference),orders=details),indent=2))
 q=quality(out,arm);q['returncode']=p.returncode;q['calibration']='refit_new_ThAr_centroids';(out/'quality.json').write_text(json.dumps(q,indent=2));return q
