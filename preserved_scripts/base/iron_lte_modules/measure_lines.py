import os
from pathlib import Path
import numpy as np,json,csv
from astropy.io import fits
from scipy.optimize import least_squares
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
p=Path(os.environ.get('HIRES_ANALYSIS_DIR',Path(__file__).parent));source=Path(json.loads((p/'analysis_config.json').read_text())['source']);arms=[]
for fp in sorted(source.glob('*final_ccd*.fits')):
 with fits.open(fp) as h:
  d=h[1].data;q=np.isfinite(d['WAVE']+d['FLUX']+d['ERR'])&(d['ERR']>0)
  if 'MASK' in d.names:q&=d['MASK']==0
  arms.append((fp.name,np.array(d['WAVE'][q]),np.array(d['FLUX'][q]),np.array(d['ERR'][q])))
lines=[]
for sp in ['feI','feII']:
 for line in (Path('/home/aguado/linemake-master/mooglists')/(sp+'.moog')).read_text().splitlines():
  t=line.split()
  if len(t)<4:continue
  lam,code,ep,gf=map(float,t[:4])
  if 4000<lam<6800:lines.append(dict(species=sp,lambda_A=lam,ep_eV=ep,loggf=gf,gf_source=t[-1]))
rows=[];profiles=[]
for line in lines:
 center=line['lambda_A'];choices=[]
 for name,w,f,e in arms:
  q=abs(w-center)<.8
  if q.sum()>25 and w[q].min()<center-.6 and w[q].max()>center+.6:choices.append((float(np.median(1/e[q])),name,w[q],f[q],e[q]))
 if not choices:continue
 _,name,w,y,e=max(choices,key=lambda a:a[0]);x=w-center
 noise=1.4826*np.median(abs(np.diff(y)-np.median(np.diff(y))))/np.sqrt(2);e=np.maximum(e,noise*.5)
 # Fit continuum and a resolved Gaussian; robust loss resists unrelated distant blends.
 def pred(t):return t[0]+t[1]*x-t[2]*np.exp(-.5*((x-t[3])/t[4])**2)
 ini=[np.percentile(y,80),0,max(.005,min(.7,np.percentile(y,80)-np.min(y[abs(x)<.15]))),0,center/37000/2.355]
 fit=least_squares(lambda t:(pred(t)-y)/e,ini,bounds=([.6,-.3,0,-.16,.025],[1.4,.3,1,.16,.22]),loss='soft_l1')
 t=fit.x;core=abs(x-t[3])<3*t[4];chi=float(np.mean(((pred(t)-y)/e)[core]**2));cov=np.linalg.pinv(fit.jac.T@fit.jac)*max(1,chi);ew=t[2]*t[4]*np.sqrt(2*np.pi)/t[0]*1000;grad=np.array([-ew/t[0],0,ew/max(t[2],1e-8),0,ew/t[4]]);err=float(np.sqrt(grad@cov@grad));sn=ew/max(err,1e-6)
 reason=[]
 if not 5<ew<120:reason.append('EW_range')
 if sn<5:reason.append('low_significance')
 if abs(t[3])>.08:reason.append('centroid')
 if not .65<2.355*t[4]/(center/37000)<1.9:reason.append('width_blend')
 if chi>4:reason.append('profile_residual')
 row=dict(**line,ccd=name[-9:-5],EW_mA=float(ew),EW_err_mA=err,significance=float(sn),sigma_A=float(t[4]),offset_A=float(t[3]),continuum=float(t[0]),chi2_core=chi,accepted=not reason,rejection=';'.join(reason));rows.append(row);profiles.append((w,y,e,pred(t),row))
(p/'iron_measurements_all.json').write_text(json.dumps(rows,indent=2));keep=[r for r in rows if r['accepted']];(p/'iron_measurements_selected.json').write_text(json.dumps(keep,indent=2))
if not rows:raise RuntimeError('No usable Fe windows in this setup')
with (p/'iron_measurements.csv').open('w') as f:wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
with PdfPages(p/'iron_line_measurements.pdf') as pdf:
 for start in range(0,len(profiles),12):
  fig,axs=plt.subplots(4,3,figsize=(14,12))
  for ax,(w,y,e,fit,r) in zip(axs.flat,profiles[start:start+12]):
   ax.plot(w,y,'k-',lw=.7);ax.plot(w,fit,'C1');ax.set_title(f"{r['species']} {r['lambda_A']:.3f}: {r['EW_mA']:.1f}±{r['EW_err_mA']:.1f} mÅ\n"+('ACCEPT' if r['accepted'] else r['rejection']),fontsize=8);ax.ticklabel_format(useOffset=False,axis='x')
  for ax in axs.flat[len(profiles[start:start+12]):]:ax.axis('off')
  fig.tight_layout();pdf.savefig(fig);plt.close(fig)
print('measured',len(rows),'accepted',len(keep),{s:sum(r['species']==s for r in keep) for s in ['feI','feII']},flush=True)
