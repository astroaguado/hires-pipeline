from pathlib import Path
import json,csv,numpy as np
from astropy.io import fits
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parent;D=R.parent.parent
cases=[Path(x['experiment'])for x in json.load(open(R/'existing_cases.json'))]
cases+=list((R/'targets').glob('*'))+list((R/'halpha_raw_only/targets').glob('*'))
y=D/'desi/keck_2026B_bis/targets/ye_36160';cases+=[y/'full_july_recovery_20261005']
cases+=list((D/'HIRES_definitivo/J0815/targets').glob('*'))
rows=[]
for dst in cases:
 if not(dst/'complete.json').exists():continue
 for p in (dst/'outputs').glob('*final_ccd*.fits'):
  with fits.open(p)as h:
   a=h[1].data;w=a['WAVE'];f=a['FLUX'];e=a['ERR'];g=np.isfinite(w)&np.isfinite(f)&np.isfinite(e)&(e>0);ha=g&(w>6561)&(w<6565)
   rows.append(dict(experiment=str(dst),product=str(p),wmin=float(w[g].min())if g.any()else None,wmax=float(w[g].max())if g.any()else None,halpha_pixels=int(ha.sum())))
with (R/'final_product_validation.csv').open('w')as f:
 wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
fig,axes=plt.subplots(2,1,figsize=(11,7),sharex=True);stats=[]
for label,dst in [('Antes',y/'outputs'),('Julio reextraído + octubre',y/'full_july_recovery_20261005/outputs')]:
 p=next(dst.glob('*coadd_ccd1.fits'))
 with fits.open(p)as h:
  w=h['WAVE'].data;f=h['FLUX'].data;e=h['ERR'].data;n=h['NEXP'].data
  for i in range(len(w)):
   g=(w[i]>3450)&(w[i]<3900)&np.isfinite(f[i])&(e[i]>0)
   if g.any():
    axes[0].plot(w[i,g],n[i,g],lw=.7,label=label if i==np.flatnonzero(((w>3450)&(w<3900)&np.isfinite(f)&(e>0)).any(axis=1))[0]else None)
  for lo,hi in [(3505,3530),(3550,3570),(3600,3620),(3700,3720),(3800,3820)]:
   g=(w>lo)&(w<hi)&np.isfinite(f)&(e>0);stats.append(dict(version=label,lo=lo,hi=hi,pixels=int(g.sum()),median_snr=float(np.median(f[g]/e[g]))if g.any()else None,max_nexp=int(n[g].max())if g.any()else 0))
  # Bin S/N for legibility, without changing saved scientific products.
  xx=[];ss=[]
  for lo in np.arange(3450,3900,2):
   g=(w>=lo)&(w<lo+2)&np.isfinite(f)&(e>0)
   if g.any():xx.append(lo+1);ss.append(np.median(f[g]/e[g]))
  axes[1].plot(xx,ss,lw=1,label=label)
axes[0].set_ylabel('N exposiciones');axes[1].set_ylabel('Mediana Flux / Err (2 Å)');axes[1].set_xlabel('Longitud de onda del coadd (Å)')
for ax in axes:ax.grid(alpha=.2);ax.legend()
fig.suptitle('ye_36160: contribución de la exposición de julio recuperada');fig.tight_layout();fig.savefig(R/'ye36160_blue_comparison.png',dpi=160)
(R/'ye36160_blue_comparison.json').write_text(json.dumps(stats,indent=2))
summary=dict(experiments=len({r['experiment']for r in rows}),experiments_with_final_halpha=len({r['experiment']for r in rows if r['halpha_pixels']>20}),final_products=len(rows));(R/'validation_summary.json').write_text(json.dumps(summary,indent=2));print(summary);print(stats)
