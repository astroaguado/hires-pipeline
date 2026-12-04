from pathlib import Path
import json,csv,sys,subprocess,concurrent.futures,os
R=Path(__file__).resolve().parent;SH=R.parent.parent/'HIRES_keck_shared';dirs=sorted({str(Path(x['product']).parent)for x in csv.DictReader(open(R/'final_product_validation.csv'))})
def job(d):
 env={**os.environ,'HIRES_POSTPROCESS_INPUT_DIR':d,'HIRES_POSTPROCESS_OUTPUT_DIR':d,'MPLCONFIGDIR':'/tmp/hires_recovery_mpl','MPLBACKEND':'Agg','OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'}
 with (Path(d)/'postprocess_refresh.log').open('w')as f:p=subprocess.run([sys.executable,str(SH/'hires_postprocess.py')],env=env,stdout=f,stderr=subprocess.STDOUT)
 print(d,p.returncode,flush=True);return dict(output=d,returncode=p.returncode)
with concurrent.futures.ThreadPoolExecutor(max_workers=3)as pool:results=list(pool.map(job,dirs))
(R/'postprocess_refresh_results.json').write_text(json.dumps(results,indent=2))
