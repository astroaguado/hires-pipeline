"""Drop newly identified blends only if the existing atmosphere still passes equilibrium."""
import json,numpy as np
from equilibrium import p,diagnostics
par=json.loads((p/'parameters_LTE.json').read_text());check=json.loads((p/'chemical_mixture_blend_check.json').read_text());bad={r['lambda_A'] for r in check['newly_blended']};rows=json.loads((p/f"iron_abundances_iteration{par['iteration']}.json").read_text());changed=False
for r in rows:
 if r['used'] and r['lambda_A'] in bad:r['used']=False;r['chemical_blend_rejection']=True;changed=True
if changed:
 a=np.array([r['A_Fe'] for r in rows]);ae=np.array([r['err_A_Fe'] for r in rows]);mask=np.array([r['used'] for r in rows]);res,d=diagnostics(a,ae,mask,[par['Teff'],par['logg'],par['FeH']])
 if not(abs(res[0])<.008 and abs(res[1])<.025 and abs(res[2])<.025):raise RuntimeError('Fitted-mixture blends break equilibrium: a further atmosphere iteration is required')
 hist=json.loads((p/'equilibrium_history.json').read_text());n=hist[-1]['iteration']+1;state=dict(iteration=n,Teff=par['Teff'],logg=par['logg'],FeH=par['FeH'],phase='chemical_mixture_mask_validation_same_atmosphere',**d);hist.append(state);(p/'equilibrium_history.json').write_text(json.dumps(hist,indent=2));(p/f'iron_abundances_iteration{n}.json').write_text(json.dumps(rows,indent=2));par.update(state);(p/'parameters_LTE.json').write_text(json.dumps(par,indent=2))
 print('Final clean sample',d['n_feI'],d['n_feII'],'same atmosphere passes equilibrium')
else:print('No additional chemical-mixture blends to remove')
