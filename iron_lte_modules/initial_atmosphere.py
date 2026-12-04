"""Build the documented numerical seed; no stellar-parameter catalog is read."""
from pathlib import Path
import os,json,subprocess
p=Path(os.environ.get('HIRES_ANALYSIS_DIR',Path(__file__).parent));config=json.loads((p/'analysis_config.json').read_text());t,g,m=config['initial_seed'];out=p/'atmospheres/initial';out.mkdir(parents=True,exist_ok=True)
if not (out/'initial.7').exists():
 env=os.environ.copy();env['KURUCZ']='/home/aguado/mkk-atlas9-main';env['PATH']='/home/aguado/mkk-atlas9-main/perl:'+env['PATH'];alpha=config['alpha_structure']
 cmd=['perl','/home/aguado/mkk-atlas9-main/perl/mkk',str(t),str(g),f'METALS={m}','MICRO=2','NAME=initial']+[f'{el}={alpha}' for el in ['O','Mg','Si','Ca','Ti']]
 with (out/'mkk.log').open('w') as f:subprocess.run(cmd,cwd=out,env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
 if not (out/'initial.7').exists() or '--- Convergence:' not in (out/'mkk.log').read_text():raise RuntimeError('Initial atmosphere did not converge')
print('Initial atmosphere ready')
