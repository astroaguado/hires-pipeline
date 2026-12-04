from pathlib import Path
import numpy as np,json,os
from synthesis import p,synple,synth
from equilibrium import equivalent_widths,lines

def run(final=False):
 dt=np.dtype([('n','<i4'),('f','<f8',(10,)),('j','<i4',(7,)),('n2','<i4')]);path=p/'background_curated.11'
 if not path.exists():
  a=np.fromfile('/home/aguado/Desktop/desi/desi_candidates/synple/linelists/gfATO.19.11',dtype=dt)
  b=np.fromfile(p/'iron_curated.11',dtype=dt)[1:-1]
  for r in b:
   ix=np.flatnonzero((abs(a['f'][:,0]-r['f'][0])<.004)&(abs(a['f'][:,1]-r['f'][1])<.001));k=ix[np.argmin(abs(np.minimum(a['f'][ix,3],a['f'][ix,5])-min(r['f'][3],r['f'][5])))];a[k]=r
  a=a[np.argsort(a['f'][:,0])];a.tofile(path);(p/'background_curated.00').write_text(f"{len(a)}\n{a['f'][0,0]}\n{a['f'][-1,0]}\n")
 params=json.loads((p/'parameters_LTE.json').read_text()) if final else None
 model=Path(params['atmosphere']) if final else p/'atmospheres/initial/initial.7'
 xi=params['xi'] if final else 1.697861135
 iron_spectrum=synth(model,'final_iron_'+model.parent.name) if final else np.load(p/'synthesis/initial_zero/spectrum.npz')
 suffix='_final' if final else ''
 out=p/('synthesis/background_final_'+model.parent.name if final else 'synthesis/background_initial');out.mkdir(parents=True,exist_ok=True);target=out/'spectrum.npz'
 if not target.exists():
  os.chdir(out)
  ll=[str(path)]+list(synple.linelist0[1:]);s=synple.mpsyn(str(model),(3990.,6810.),dw=.01,vmicro=xi,nthreads=4,linelist=ll)
  np.savez(target,wave=s[0],flux=s[1],continuum=s[2])
 full=equivalent_widths(np.load(target));iron=equivalent_widths(iron_spectrum);blend=np.maximum(0,(full-iron)/np.maximum(full,.01))
 nearest=np.array([min(abs(r['lambda_A']-o['lambda_A']) for o in lines if o is not r) for r in lines]);mask=(blend<.12)&(full>0)&(iron>0)&(nearest>.9)
 (p/('blend_mask'+suffix+'.json')).write_text(json.dumps(mask.tolist(),indent=2));(p/('blend_diagnostics'+suffix+'.json')).write_text(json.dumps([dict(lambda_A=r['lambda_A'],species=r['species'],EW_full=float(f),EW_iron=float(i),blend_fraction=float(b),accepted=bool(m)) for r,f,i,b,m in zip(lines,full,iron,blend,mask)],indent=2))
 print('BLEND CLEAN',int(mask.sum()),'of',len(mask),flush=True)
if __name__=='__main__':
 import sys
 run('--final' in sys.argv)
