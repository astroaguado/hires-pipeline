from pathlib import Path
import sys,json,copy
import numpy as np
from astropy.io import fits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'vendor'));sys.path.insert(0,'/home/aguado/Desktop/HIRES_keck_shared')
from pyreduce.continuum_normalization import continuum_normalize
import hires_frozen_merge as fm
import hires_order_merge as om
obj=sys.argv[1];setup=next((Path('/home/aguado/Desktop/HIRES_definitivo/objects/DESI')/obj).glob('setup*'))
inputs=setup/'experiments/normalization_control_20261016/inputs';out=setup/'experiments/pyreduce_fitmask_20261016';out.mkdir(parents=True,exist_ok=True)
# Fixed masks in stellar rest air wavelength; telluric mask is conservative,
# not an exposure-by-exposure telluric transmission model.
regions=om.PROTECTED+((4220,4450),(6270,6335),(7150,7400))
def fit(w,f,e):
 good=np.isfinite(w+f+e)&(e>0)&(e<.1)&(np.abs(f)<3)&om.continuum_mask(w,regions)
 # Exclude only from fitting; preserve science pixels and real gaps in output.
 # Fit on 0.15-A robust bins, to suppress pixel-noise peaks, no science smoothing.
 edges=np.arange(w[good].min(),w[good].max()+.15,.15);idx=np.digitize(w[good],edges);xx=[];yy=[];ee=[]
 wg,fg,eg=w[good],f[good],e[good]
 starts=np.r_[0,np.flatnonzero(np.diff(idx))+1];ends=np.r_[starts[1:],len(idx)]
 for start,end in zip(starts,ends):
  if end-start<2:continue
  sl=slice(start,end);xx.append(np.median(wg[sl]));yy.append(np.median(fg[sl]));ee.append(np.sqrt(np.sum(eg[sl]**2))/(end-start))
 x,y,z=map(np.array,(xx,yy,ee));mask=~np.isfinite(x+y+z)
 a=lambda v:np.ma.array(v[None,:],mask=mask[None,:])
 c=continuum_normalize(a(y*1000),a(x),a(np.ones_like(y)*1000),a(z*1000),iterations=10,plot=False)/1000
 cont=np.interp(w,x,np.asarray(c)[0]);
 if not np.all(np.isfinite(cont)) or np.min(cont)<.2 or np.max(cont)>5:raise ValueError('Invalid residual continuum; experiment rejected')
 return cont
rows=[]
for ccd in range(1,4):
 src=next(inputs.glob(f'*coadd_ccd{ccd}.fits'));n=fm.normalize(src);base,data=fm.merge(n)
 w,f,e=base['wave'],base['flux'],base['err'];c=fit(w,f,e)
 candidate=copy.deepcopy(n)
 for i,ww in enumerate(n['wave']):
  cc=np.interp(ww,w,c);candidate['flux'][i]/=cc;candidate['err'][i]/=cc;candidate['continuum'][i]*=cc
 r,dd=fm.merge(candidate);dest=out/src.name.replace('coadd','final');fm.write(dest,src,candidate,r)
 with fits.open(dest,mode='update') as h:h[0].header['TESTONLY']=True;h[0].header['CNORM']='Legacy per-order preconditioner plus PyReduce global continuum';h[0].header['MERGEALG']='PYREDUCE_TEST';h[0].add_checksum()
 # Refit continuum after injecting a narrow and a broad multiplicative line.
 tests=[]
 centers={1:[(4500.,.08),(4861.,8.)],2:[(5450.,.08),(6563.,8.)],3:[(7050.,.08)]}[ccd]
 for cen,sig in centers:
  g=np.isfinite(f+e)&(e>0)&(abs(w-cen)<5*sig)
  if g.sum()<5:continue
  profile=.1*np.exp(-.5*((w-cen)/sig)**2);fi=f*(1-profile);ci=fit(w,fi,e)
  # Difference of normalized spectra vs injected absorption on fixed continuum.
  expected=np.trapz((f/c*profile)[g],w[g]);measured=np.trapz((f/c-fi/ci)[g],w[g]);tests.append(dict(center=cen,sigma=sig,refit_EW_bias=measured/expected-1))
 fig,axs=plt.subplots(3,1,figsize=(15,9),sharex=True)
 axs[0].plot(w,f,lw=.4);axs[0].set(title='Frozen coadd: current normalization',ylim=(.2,1.4))
 axs[1].plot(w,c,lw=.7);axs[1].set(title='PyReduce fitted global residual continuum',ylabel='Correction factor')
 axs[2].plot(r['wave'],r['flux'],lw=.4);axs[2].set(title='Experimental normalized spectrum',ylim=(.2,1.4),xlabel='Rest air wavelength (Å)')
 for ax in (axs[0],axs[2]):ax.set_ylabel('Normalized flux');ax.axhline(1,color='gray',lw=.5)
 fig.suptitle(f'{obj} CCD{ccd}');fig.tight_layout();fig.savefig(out/f'comparison_ccd{ccd}.png',dpi=140);plt.close(fig)
 checks=fm.line_checks(candidate,dd,r);row=dict(ccd=ccd,input_sha256=fm.sha(src),continuum_range=np.percentile(c,[0,5,50,95,100]).tolist(),injections=tests,max_merge_line_bias=max((abs(t['area_bias']) for t in checks),default=0));rows.append(row);(out/'report.json').write_text(json.dumps(rows,indent=2));print(obj,row,flush=True)
