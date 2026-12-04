"""Internal statistical errors and line-selection/continuum sensitivity.
Not a substitute for atmosphere, NLTE, atomic-data, or external-gravity systematics.
"""
import json,numpy as np
from equilibrium import p,lines,diagnostics

def run():
 params=json.loads((p/'parameters_LTE.json').read_text());par=np.array([params['Teff'],params['logg'],params['FeH']]);n=params['iteration'];rows=json.loads((p/f'iron_abundances_iteration{n}.json').read_text());a=np.array([r['A_Fe'] for r in rows]);ae=np.array([r['err_A_Fe'] for r in rows]);mask=np.array([r['used'] for r in rows]);jf=p/'jacobian_validation.json';J=np.array(json.loads((jf if jf.exists() else p/f'jacobian_iteration{n-1}.json').read_text())['jacobian']);inv=np.linalg.inv(J);r0,d=diagnostics(a,ae,mask,par);rng=np.random.default_rng(20261202)
 scatter={}
 for sp in ['feI','feII']:
  values=np.array([r['A_Fe'] for r in rows if r['used'] and r['species']==sp]);scatter[sp]=float(max(.06,1.4826*np.median(abs(values-np.median(values)))))
 floor=np.array([scatter[r['species']] for r in rows]);draws=[]
 for i in range(500):
  # Include 0.06 dex line-to-line floor, not merely photon noise.
  aa=a+rng.normal(size=len(a))*np.hypot(ae,floor);rr,_=diagnostics(aa,ae,mask,par);draws.append(-inv@(rr-r0))
 draws=np.array(draws);cov=np.cov(draws,rowvar=False);tests=[]
 for name,m in [('EP_ge_2',mask&np.array([r['species']=='feII' or r['ep_eV']>=2 for r in rows])),('EW_lt_60',mask&np.array([r['EW_mA']<60 for r in rows])),('lambda_gt_4500',mask&np.array([r['lambda_A']>4500 for r in rows]))]:
  try:rr,dd=diagnostics(a,ae,m,par);tests.append(dict(test=name,parameter_shift_linearized=(-inv@(rr-r0)).tolist(),**dd))
  except RuntimeError as ex:tests.append(dict(test=name,status=str(ex)))
 for sign in [-1,1]:
  delta=np.array([.003*np.sqrt(2*np.pi)*r['sigma_A']*1000 for r in rows])*ae/np.array([r['EW_err_mA'] for r in rows]);rr,dd=diagnostics(a+sign*delta,ae,mask,par);tests.append(dict(test=f'continuum_{sign*.3:+.1f}_percent',parameter_shift_linearized=(-inv@(rr-r0)).tolist(),**dd))
 ep=np.array([r['ep_eV'] for r in rows]);rew=np.log10([r['EW_mA']/1000/r['lambda_A'] for r in rows]);q=mask&np.array([r['species']=='feI' for r in rows]);X=np.array([np.ones(q.sum()),ep[q]-2.5,rew[q]+5.5]).T;beta=np.linalg.lstsq(X,a[q],rcond=None)[0];res=a[q]-X@beta;bcov=np.linalg.inv(X.T@X)*np.sum(res**2)/(q.sum()-3)
 out=dict(parameter_order=['Teff_K','logg_dex','FeH_dex'],internal_sigma=np.sqrt(np.diag(cov)).tolist(),internal_covariance=cov.tolist(),draws=500,line_floor_dex=scatter,jacobian_source='final_response' if jf.exists() else f'iteration{n-1}',sensitivity_tests=tests,multivariate_ep_rew_slopes=beta[1:].tolist(),multivariate_slope_errors=np.sqrt(np.diag(bcov))[1:].tolist(),interpretation='Internal LTE uncertainties only; linearized sensitivities are not independently reoptimized solutions')
 (p/'parameter_validation.json').write_text(json.dumps(out,indent=2));np.savetxt(p/'parameter_MC_shifts.txt',draws,header='delta_Teff_K delta_logg delta_FeH');print(json.dumps(out,indent=2))
if __name__=='__main__':run()
