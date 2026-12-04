import json,numpy as np
from scipy.ndimage import gaussian_filter1d
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from element_synthesis import read_arms,p
from equilibrium import atmosphere
par=json.loads((p/'parameters_LTE.json').read_text());model,tag=atmosphere([par['Teff'],par['logg'],par['FeH']]);s=np.load(p/'synthesis'/(tag+'_fe+0.00')/'spectrum.npz');sw=s['wave'];sigma=sw/(37500*2.35482*.01)
rows=json.loads((p/f"iron_abundances_iteration{par['iteration']}.json").read_text());arms=read_arms();profiles=[]
for r in rows:
 if not r['used']:continue
 l=r['lambda_A'];options=[]
 for w,f,e in arms:
  q=abs(w-l)<.65
  if q.sum()>15:options.append((np.median(e[q]),w[q],f[q],e[q]))
 _,w,y,e=min(options,key=lambda o:o[0]);q=abs(sw-l)<2;f=gaussian_filter1d(s['flux'][q],l/(37500*2.35482*.01))/gaussian_filter1d(s['continuum'][q],l/(37500*2.35482*.01));pred=np.interp(w-r['offset_A'],sw[q],f)
 profiles.append((r,w,y/r['continuum'],e/r['continuum'],pred))
with PdfPages(p/'iron_final_synthesis_profiles.pdf') as pdf:
 for start in range(0,len(profiles),12):
  fig,axs=plt.subplots(4,3,figsize=(14,12))
  for ax,(r,w,y,e,pred) in zip(axs.flat,profiles[start:start+12]):
   ax.plot(w,y,'k',lw=.8,label='Observed / local continuum');ax.plot(w,pred,'C1',lw=1,label='Common Fe abundance, LTE');ax.fill_between(w,y-e,y+e,color='gray',alpha=.15);ax.axvline(r['lambda_A'],color='gray',ls=':',lw=.6);ax.set_title(f"{r['species']} {r['lambda_A']:.3f} Å; EP={r['ep_eV']:.2f} eV\nEW={r['EW_mA']:.1f} mÅ; A(Fe)={r['A_Fe']:.2f}",fontsize=9);ax.ticklabel_format(useOffset=False,axis='x');ax.set_xlabel('Rest air wavelength (Å)');ax.set_ylabel('Normalized flux')
  for ax in axs.flat[len(profiles[start:start+12]):]:ax.axis('off')
  axs.flat[0].legend(fontsize=6);fig.tight_layout();pdf.savefig(fig)
  if start==0:fig.savefig(p/'iron_final_synthesis_examples.png',dpi=150)
  plt.close(fig)
