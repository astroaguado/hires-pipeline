import os
from pathlib import Path
import json,numpy as np
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(os.environ.get('HIRES_ANALYSIS_DIR',Path(__file__).parent))
OBJECT=json.loads((p/'analysis_config.json').read_text())['object']
h=json.loads((p/'equilibrium_history.json').read_text());last=h[-1]['iteration'];rows=json.loads((p/f'iron_abundances_iteration{last}.json').read_text())
fig,axs=plt.subplots(2,2,figsize=(12,8));colors={'feI':'C0','feII':'C1'}
for sp in ['feI','feII']:
 r=[x for x in rows if x['used'] and x['species']==sp];a=np.array([x['A_Fe'] for x in r]);e=np.array([x['err_A_Fe'] for x in r]);ep=np.array([x['ep_eV'] for x in r]);red=np.log10([x['EW_mA']/1000/x['lambda_A'] for x in r]);wav=np.array([x['lambda_A'] for x in r]);
 for ax,x,label in [(axs[0,0],ep,'Lower excitation potential (eV)'),(axs[0,1],red,'log(EW/λ)'),(axs[1,0],wav,'Rest air wavelength (Å)')]:
  ax.errorbar(x,a,yerr=e,fmt='o',ms=4,color=colors[sp],alpha=.8,label=f'{sp}: {len(r)} lines');ax.set_xlabel(label);ax.set_ylabel('A(Fe)');ax.axhline(np.median(a),color=colors[sp],ls=':',lw=.8)
axs[0,0].legend();axs[1,1].axis('off');s=h[-1];text=f"{OBJECT} — LTE iteration {last}\n\nTeff = {s['Teff']:.0f} K\nlog g = {s['logg']:.3f}\n[Fe/H] = {s['FeH']:.3f}\nξ = {s['xi']:.2f} km/s\n\nExcitation slope = {s['slope_EP']:+.4f} dex/eV\nFe I − Fe II = {s['ion_difference']:+.4f} dex\n\nInternal equilibrium; NLTE not applied.\nError bars: line measurement only."
axs[1,1].text(.05,.95,text,va='top',fontsize=12);fig.tight_layout();fig.savefig(p/'iron_equilibrium.png',dpi=150);fig.savefig(p/'iron_equilibrium.pdf');plt.close(fig)
