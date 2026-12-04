import json,numpy as np
from equilibrium import p,lines,abundance,diagnostics,equivalent_widths
from synthesis import synth

def run():
 params=json.loads((p/'parameters_LTE.json').read_text());par=np.array([params['Teff'],params['logg'],params['FeH']]);rows=json.loads((p/f"iron_abundances_iteration{params['iteration']}.json").read_text());mask=np.array([r['used'] for r in rows]);a,ae,ew,model,tag=abundance(par);r,d=diagnostics(a,ae,mask,par);steps=np.array([100.,.2,.15]);J=np.zeros((3,3))
 for j in range(3):
  pp=par.copy();pp[j]+=steps[j];aa,ee,_,_,_=abundance(pp);rr,_=diagnostics(aa,ee,mask,pp);J[:,j]=(rr-r)/steps[j];print('FINAL RESPONSE',j,J[:,j],flush=True)
 inv=np.linalg.inv(J);xi=params['xi'];micro_tests=[]
 for delta in [-.2,.2]:
  s=synth(model,tag+f'_xi{xi+delta:.3f}',xi=xi+delta);new=equivalent_widths(s);s0=synth(model,tag+'_fe+0.00');old=equivalent_widths(s0);sensitivity=ae/np.array([r['EW_err_mA'] for r in rows])*np.array([r['EW_mA'] for r in rows])*np.log(10);aa=a-np.log10(np.maximum(new,.001)/np.maximum(old,.001))*sensitivity;rr,dd=diagnostics(aa,ae,mask,par);micro_tests.append(dict(delta_xi=delta,parameter_shift_linearized=(-inv@(rr-r)).tolist(),**dd))
 (p/'jacobian_validation.json').write_text(json.dumps(dict(jacobian=J.tolist(),steps=steps.tolist(),at_parameters=par.tolist(),micro_sensitivity=micro_tests),indent=2))
if __name__=='__main__':run()
