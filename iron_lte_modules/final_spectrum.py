"""Full-range synthesis and iron-blend sensitivity to the fitted chemical mixture."""
import os,json,numpy as np
from scipy.ndimage import gaussian_filter1d
from astropy.io import fits
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from element_synthesis import p,synple,read_arms,FEATURES
from equilibrium import equivalent_widths,diagnostics,lines,atmosphere

OBJECT=json.loads((p/'analysis_config.json').read_text())['object']

def run():
 par=json.loads((p/'parameters_LTE.json').read_text());summary=json.loads((p/'element_abundances_summary.json').read_text());abu=np.array(synple.read_model(par['atmosphere'])[4]);updated={}
 for r in summary['results']:
  if r['n']>0 and r['element']!='O':
   z=FEATURES[r['element']][0];abu[z-1]=10**(r['A_X']-12);updated[r['element']]=r['A_X']
 upper_bounds={}
 detail=json.loads((p/'element_abundances_lines.json').read_text())
 for r in summary['results']:
  if r['n']>0:continue
  limits=[x['A_X_upper_3sigma'] for x in detail if x['element']==r['element'] and x.get('A_X_upper_3sigma') is not None and x['core_coverage_ok'] and x['status']=='upper_limit_or_unreliable']
  if limits:
   z=FEATURES[r['element']][0];bound=min(limits)
   if np.log10(abu[z-1])+12>bound:abu[z-1]=10**(bound-12);upper_bounds[r['element']]=bound
 # O triplet is a provisional single-line LTE result; retain the atmosphere O for consistency with the CH fit.
 out=p/'synthesis/fitted_chemical_mixture';out.mkdir(parents=True,exist_ok=True);target=out/'spectrum.npz';meta=dict(atmosphere=par['atmosphere'],xi=par['xi'],abundances_A=updated,O_fixed_A=float(np.log10(abu[7])+12),upper_bounds_used=upper_bounds)
 if target.exists() and json.loads((out/'metadata.json').read_text())!=meta:raise RuntimeError('Full-synthesis cache mismatch')
 if not target.exists():
  os.chdir(out);s=synple.mpsyn(par['atmosphere'],(3550.,8000.),dw=.01,vmicro=par['xi'],abu=abu,linelist=[str(p/'background_hfs.11')]+list(synple.linelist0[1:]),nthreads=4);np.savez(target,wave=s[0],flux=s[1],continuum=s[2]);(out/'metadata.json').write_text(json.dumps(meta,indent=2))
 s=np.load(target);full=equivalent_widths(s);_,tag=atmosphere([par['Teff'],par['logg'],par['FeH']]);iron=equivalent_widths(np.load(p/'synthesis'/(tag+'_fe+0.00')/'spectrum.npz'));fraction=np.maximum(0,(full-iron)/np.maximum(full,.01));rr=json.loads((p/f"iron_abundances_iteration{par['iteration']}.json").read_text());mask=np.array([r['used'] for r in rr]);clean=mask&(fraction<.12);a=np.array([r['A_Fe'] for r in rr]);ae=np.array([r['err_A_Fe'] for r in rr])
 if par.get('parameters_source')=='user_exception_DESI83069':
  check=dict(newly_blended=[dict(lambda_A=r['lambda_A'],species=r['species'],blend_fraction=float(f)) for r,f,m,c in zip(rr,fraction,mask,clean) if m and not c],fixed_Teff_logg=True,n_clean=int(clean.sum()))
  (p/'chemical_mixture_blend_check.json').write_text(json.dumps(check,indent=2))
 else:
  res,d=diagnostics(a,ae,clean,[par['Teff'],par['logg'],par['FeH']]);J=np.array(json.loads((p/'jacobian_validation.json').read_text())['jacobian']);r0,_=diagnostics(a,ae,mask,[par['Teff'],par['logg'],par['FeH']]);check=dict(newly_blended=[dict(lambda_A=r['lambda_A'],species=r['species'],blend_fraction=float(f)) for r,f,m,c in zip(rr,fraction,mask,clean) if m and not c],parameter_shift_linearized=np.linalg.solve(J,-(res-r0)).tolist(),**d);(p/'chemical_mixture_blend_check.json').write_text(json.dumps(check,indent=2))
 w=s['wave'];lw=np.linspace(np.log(w[0]),np.log(w[-1]),len(w));wl=np.exp(lw);sigma=1/37500/2.35482/(lw[1]-lw[0]);conv=gaussian_filter1d(np.interp(wl,w,s['flux']),sigma)/gaussian_filter1d(np.interp(wl,w,s['continuum']),sigma)
 hdr=fits.Header();hdr['TEFF']=par['Teff'];hdr['LOGG']=par['logg'];hdr['FEH']=par['FeH'];hdr['VMICRO']=par['xi'];hdr['RESOL']=37500;hdr['WAVEFRM']='REST AIR';hdr['LTE']=True;hdr['COMMENT']='Experimental synthetic spectrum; chemical-mixture metadata in synthesis/fitted_chemical_mixture/metadata.json'
 tab=fits.BinTableHDU.from_columns([fits.Column(name='WAVE',format='D',unit='Angstrom',array=wl),fits.Column(name='FLUX',format='D',array=conv)]);fits.HDUList([fits.PrimaryHDU(header=hdr),tab]).writeto(p/'synthetic_LTE.fits',overwrite=True)
 with PdfPages(p/'synthesis_overview.pdf') as pdf:
  for arm,(wave,obs,err) in enumerate(read_arms(),1):
   fig,axs=plt.subplots(4,1,figsize=(14,10));edges=np.linspace(wave.min(),wave.max(),5)
   for ax,lo,hi in zip(axs,edges[:-1],edges[1:]):
    q=(wave>=lo)&(wave<=hi);ax.plot(wave[q],obs[q],'k',lw=.45,label='Observed');q2=(wl>=lo)&(wl<=hi);ax.plot(wl[q2],conv[q2],color='C1',alpha=.7,lw=.5,label='LTE synthesis');ax.set(xlim=(lo,hi),ylim=(0,1.15),ylabel='Normalized flux');ax.set_xlabel('Rest air wavelength (Å)')
   axs[0].set_title(f"{OBJECT} — CCD{arm} — Teff={par['Teff']:.0f} K, log g={par['logg']:.2f}, [Fe/H]={par['FeH']:.2f}");axs[0].legend();fig.tight_layout();pdf.savefig(fig);plt.close(fig)
 print('CHEMICAL MIXTURE CHECK',json.dumps(check),flush=True)
if __name__=='__main__':run()
