import json,numpy as np
from equilibrium import p,lines,abundance,diagnostics

def run():
 params=json.loads((p/'parameters_LTE.json').read_text());first=p/'parameters_first_pass_LTE.json'
 if not first.exists():first.write_text(json.dumps(params,indent=2))
 par=np.array([params['Teff'],params['logg'],params['FeH']]);hist=json.loads((p/'equilibrium_history.json').read_text());rows=json.loads((p/f"iron_abundances_iteration{params['iteration']}.json").read_text());mask=np.array([r['used'] for r in rows])&np.array(json.loads((p/'blend_mask_final.json').read_text()));J=np.array(json.loads((p/'jacobian_validation.json').read_text())['jacobian'])
 for iteration in range(3):
  a,ae,ew,model,tag=abundance(par);r,d=diagnostics(a,ae,mask,par);n=hist[-1]['iteration']+1;state=dict(iteration=n,Teff=float(par[0]),logg=float(par[1]),FeH=float(par[2]),phase='second_pass_updated_blends',**d);hist.append(state);print('REFINED',state,flush=True)
  (p/f'iron_abundances_iteration{n}.json').write_text(json.dumps([dict(**line,A_Fe=float(x),err_A_Fe=float(ex),used=bool(m and np.isfinite(x))) for line,x,ex,m in zip(lines,a,ae,mask)],indent=2));(p/'equilibrium_history.json').write_text(json.dumps(hist,indent=2));(p/f'jacobian_iteration{n-1}.json').write_text(json.dumps(dict(jacobian=J.tolist(),source='final_response'),indent=2))
  # Demand a second atmosphere/synthesis evaluation, even when the mask change is small.
  if iteration>=1 and abs(r[0])<.008 and abs(r[1])<.025 and abs(r[2])<.025:
   (p/'parameters_LTE.json').write_text(json.dumps(dict(**state,status='numerically_converged_LTE_pending_systematic_validation',atmosphere=str(model)),indent=2));break
  delta=np.linalg.solve(J,-r);scale=min(1.,150/max(abs(delta[0]),1),.3/max(abs(delta[1]),.01),.2/max(abs(delta[2]),.01));par+=delta*scale;par[0]=round(par[0])
 else:raise RuntimeError('Second-pass equilibrium not converged')
if __name__=='__main__':run()
