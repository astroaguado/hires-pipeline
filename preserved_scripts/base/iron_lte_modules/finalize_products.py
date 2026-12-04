import json,csv,hashlib,shutil
from pathlib import Path
from synthesis import p
par=json.loads((p/'parameters_LTE.json').read_text());rows=json.loads((p/f"iron_abundances_iteration{par['iteration']}.json").read_text())
with (p/'iron_abundances_final.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
manifest=json.loads((p/'input_provenance.json').read_text());source=Path(manifest['source']);unchanged=all(hashlib.sha256((source/name).read_bytes()).hexdigest()==sha for name,sha in manifest['files'].items())
if not unchanged:raise RuntimeError('Input FITS changed during analysis')
external=[Path('/home/aguado/Desktop/desi/keck_2025A/HIRES_sci_9103/hires_synple_pipeline.py'),Path('/home/aguado/Desktop/desi/desi_candidates/synple/synple.py'),Path('/home/aguado/mkk-atlas9-main/perl/mkk')]
code={str(f):hashlib.sha256(f.read_bytes()).hexdigest() for f in list(Path(__file__).parent.glob('*.py'))+[Path(__file__).parent.parent/'hires_iron_equilibrium_pipeline.py']+external}
check=dict(input_FITS_unchanged=unchanged,code_sha256=code,final_atmosphere_sha256=hashlib.sha256(Path(par['atmosphere']).read_bytes()).hexdigest(),LTE=True,adoption_scope='experimental',production_overwritten=False)
(p/'run_manifest.json').write_text(json.dumps(check,indent=2));logs=p/'logs';logs.mkdir(exist_ok=True)
print('Inputs unchanged; final tables and provenance saved.')
