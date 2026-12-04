"""Experimental LTE iron equilibrium; independent from catalog stellar parameters."""
from pathlib import Path
import os,json,subprocess,csv
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import least_squares
from synthesis import synth,micro,synple,p
lines=json.loads((p/'iron_synthesis_lines.json').read_text())
solar=float(np.log10(synple.read_model(str(p/'atmospheres/initial/initial.7'))[4][25])+12-json.loads((p/'analysis_config.json').read_text())['initial_seed'][2])

def atmosphere(par):
 t,g,m=par;tag=f't{t:.0f}_g{g:.3f}_m{m:.3f}';out=p/'atmospheres'/tag;out.mkdir(parents=True,exist_ok=True);model=out/'model.7'
 if not model.exists():
  env=os.environ.copy();env['KURUCZ']='/home/aguado/mkk-atlas9-main';env['PATH']='/home/aguado/mkk-atlas9-main/perl:'+env['PATH']
  cmd=['perl','/home/aguado/mkk-atlas9-main/perl/mkk',f'{t:.0f}',f'{g:.3f}',f'METALS={m:.3f}','MICRO=2','NAME=model','O=0.4','Mg=0.4','Si=0.4','Ca=0.4','Ti=0.4']
  with (out/'mkk.log').open('w') as f:subprocess.run(cmd,cwd=out,env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
  if not model.exists() or '--- Convergence:' not in (out/'mkk.log').read_text():raise RuntimeError('Atmosphere not converged '+tag)
 return model,tag

def equivalent_widths(s):
 w=s['wave'];f=s['flux']/s['continuum'];out=[]
 for r in lines:
  x=w-r['lambda_A'];q=abs(x)<.45;edge=(abs(x)>.55)&(abs(x)<.8)
  c=np.median(f[edge]);out.append(np.trapz(1-f[q]/c,w[q])*1000)
 return np.array(out)

def abundance(par,tag_override=None):
 model,tag=atmosphere(par)
 offsets=np.array([-1.3,-.65,0,.65] if par[2]>-2.2 else [-.65,0,.65]);spectra=[synth(model,tag+f'_fe{x:+.2f}',offset=x) for x in offsets]
 ew=np.array([equivalent_widths(s) for s in spectra]);base=float(spectra[list(offsets).index(0.)]['afe'])
 obs=np.array([r['EW_mA'] for r in lines]);err=np.array([r['EW_err_mA'] for r in lines]);a=np.full(len(lines),np.nan);ae=a.copy()
 for i in range(len(lines)):
  if np.all(ew[:,i]>0) and np.all(np.diff(ew[:,i])>0) and ew[0,i]<obs[i]<ew[-1,i]:
   curve=PchipInterpolator(np.log10(ew[:,i]),base+offsets);a[i]=curve(np.log10(obs[i]));ae[i]=abs(curve.derivative()(np.log10(obs[i]))*err[i]/obs[i]/np.log(10))
 return a,ae,ew,model,tag

def diagnostics(a,ae,mask,par):
 ep=np.array([r['ep_eV'] for r in lines]);sp=np.array([r['species']=='feI' for r in lines]);ok=mask&np.isfinite(a+ae);q1=ok&sp;q2=ok&~sp
 if q1.sum()<10 or q2.sum()<4:raise RuntimeError(f'Insufficient lines {q1.sum()} {q2.sum()}')
 # A 0.06 dex floor prevents a few formally precise lines dominating atomic-data systematics.
 e=np.hypot(ae,.06)
 def resid(z):return np.r_[(z[0]+z[2]*(ep[q1]-2.5)-a[q1])/e[q1],(z[1]-a[q2])/e[q2]]
 fit=least_squares(resid,[np.median(a[q1]),np.median(a[q2]),0],loss='soft_l1')
 mean1,mean2,slope=fit.x;mean_ab=(mean1+mean2)/2
 # Use Fe I mean at the actual excitation mean, avoiding a pivot extrapolation.
 mean1_actual=mean1+slope*(np.average(ep[q1],weights=1/e[q1]**2)-2.5)
 res=np.array([slope,mean1_actual-mean2,(mean1_actual+mean2)/2-solar-par[2]])
 return res,dict(n_feI=int(q1.sum()),n_feII=int(q2.sum()),slope_EP=float(slope),FeI=float(mean1_actual),FeII=float(mean2),ion_difference=float(res[1]),metallicity_residual=float(res[2]),xi=micro(*par),solar_Fe=solar)

def run():
 mask=np.array([r['EW_mA']<85 and (r['species']=='feII' or r['ep_eV']>=1.2) and min(abs(r['lambda_A']-h) for h in [4101.74,4340.47,4861.33,6562.8])>25 for r in lines])
 maskfile=p/'blend_mask.json'
 if maskfile.exists():mask&=np.array(json.loads(maskfile.read_text()),bool)
 par=np.array(json.loads((p/'analysis_config.json').read_text())['initial_seed'],dtype=float);history=[]
 for iteration in range(7):
  a,ae,ew,model,tag=abundance(par);r,d=diagnostics(a,ae,mask,par)
  state=dict(iteration=iteration,Teff=float(par[0]),logg=float(par[1]),FeH=float(par[2]),**d)
  history.append(state);(p/'equilibrium_history.json').write_text(json.dumps(history,indent=2));print('ITERATION',state,flush=True)
  rows=[dict(**line,A_Fe=float(x),err_A_Fe=float(ex),used=bool(m and np.isfinite(x))) for line,x,ex,m in zip(lines,a,ae,mask)]
  (p/f'iron_abundances_iteration{iteration}.json').write_text(json.dumps(rows,indent=2))
  if iteration>=2 and abs(r[0])<.008 and abs(r[1])<.025 and abs(r[2])<.025:
   (p/'parameters_LTE.json').write_text(json.dumps(dict(**state,status='numerically_converged_LTE_pending_systematic_validation',atmosphere=str(model)),indent=2));break
  steps=np.array([125.,.25,.2])
  if iteration%3==0:
   J=np.zeros((3,3))
   for j in range(3):
    pp=par.copy();pp[j]+=steps[j];aa,ee,_,_,_=abundance(pp);rr,_=diagnostics(aa,ee,mask,pp);J[:,j]=(rr-r)/steps[j]
  delta=np.linalg.lstsq(J,-r,rcond=None)[0];factor=min(1.,300/max(abs(delta[0]),1),.6/max(abs(delta[1]),.01),.5/max(abs(delta[2]),.01));delta*=factor
  print('UPDATE',delta.tolist(),flush=True)
  (p/f'jacobian_iteration{iteration}.json').write_text(json.dumps(dict(jacobian=J.tolist(),delta=delta.tolist(),steps=steps.tolist()),indent=2))
  par+=delta;par=np.clip(par,[4200,.3,-3.5],[6500,4.7,-.5]);par[0]=round(par[0])
 else:(p/'parameters_LTE.json').write_text(json.dumps(dict(**state,status='not_converged'),indent=2))
if __name__=='__main__':run()
