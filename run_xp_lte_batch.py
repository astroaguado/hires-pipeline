#!/usr/bin/env python3
"""Prepared XP LTE batch. Default: inspect queue only; --execute runs explicitly."""
import argparse,json,os,sys,hashlib,subprocess,csv,fcntl
from pathlib import Path
base=Path(__file__).resolve().parent
queue_path=base.parent/'quality_assessment/xp_lte_batch/queue.json'
a=argparse.ArgumentParser(description=__doc__)
a.add_argument('--execute',action='store_true');a.add_argument('--stage',choices=['screening','all'],default='screening');a.add_argument('--limit',type=int);a.add_argument('--object');args=a.parse_args()
queue=json.loads(queue_path.read_text());selected=[r for r in queue if r['status']=='prepared' and (not args.object or r['object']==args.object)]
if args.limit is not None:selected=selected[:args.limit]
for r in queue:
 if r['status']!='prepared':print('SKIP',r['object'],r['setup'],r['status'])
print('Selected:',len(selected),'stage:',args.stage,'execute:',args.execute)
if not args.execute:
 for r in selected:print(r['object'],r['setup'])
 sys.exit(0)
lock=(queue_path.parent/'run.lock').open('w');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
for r in selected:
 p=Path(r['analysis']);source=p.parent;state=p/'batch_status.json'
 if state.exists() and json.loads(state.read_text()).get('status')=='completed':continue
 status={'object':r['object'],'setup':r['setup'],'status':'running','stage':args.stage}
 def save():state.write_text(json.dumps(status,indent=2)+'\n')
 save();env=os.environ.copy();env.update(HIRES_ANALYSIS_DIR=str(p),MPLCONFIGDIR='/tmp/hires_recovery_mpl',OPENBLAS_NUM_THREADS='1');logs=p/'logs';logs.mkdir(exist_ok=True)
 def command(argv,name):
  status['active_step']=name;save()
  with (logs/(name+'.log')).open('a') as log:subprocess.run(argv,env=env,cwd=p,stdout=log,stderr=subprocess.STDOUT,check=True)
 try:
  for name,sha in r['files_sha256'].items():
   if hashlib.sha256((source/name).read_bytes()).hexdigest()!=sha:raise RuntimeError('Input changed since preparation: '+name)
  for script in ['input_qa.py','measure_lines.py']:command([sys.executable,str(base/'iron_lte_modules'/script)],script)
  lines=json.loads((p/'iron_measurements_selected.json').read_text());counts={sp:sum(x['species']==sp for x in lines) for sp in ['feI','feII']};status['candidate_lines']=counts
  if counts['feI']<10 or counts['feII']<4:
   status.update(status='pending_insufficient_Fe',note='No forced atmospheric parameters; candidate counts precede synthesis blend rejection.');save();continue
  status['status']='screening_passed';save()
  if args.stage=='all':
   for stage in ['measurements','equilibrium','validation','abundances']:
    command([sys.executable,str(base/'hires_iron_equilibrium_pipeline.py'),'--experiment',str(p),'--stage',stage],stage)
    if stage in ['equilibrium','validation']:
     par=json.loads((p/'parameters_LTE.json').read_text())
     if not par['status'].startswith('numerically_converged'):raise RuntimeError('No converged LTE equilibrium')
   status['status']='completed';status['note']='Experimental LTE; review systematic uncertainties and line flags.'
 except Exception as exc:status.update(status='pending_review',error=str(exc))
 save();print(r['object'],r['setup'],status['status'],flush=True)
