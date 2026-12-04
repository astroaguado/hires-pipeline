import sys,os,json,time
from pathlib import Path
import numpy as np
sys.path.insert(0,'/home/aguado/Desktop/desi/desi_candidates/synple');import synple
p=Path(os.environ.get('HIRES_ANALYSIS_DIR',Path(__file__).parent))

def micro(t,g,m):return .14-.08*m+4.90*(t/10000)-.47*g

def synth(model,tag,offset=0.,full=False,xi=None):
 out=p/'synthesis'/tag;out.mkdir(parents=True,exist_ok=True);target=out/'spectrum.npz'
 if target.exists():return np.load(target)
 info=synple.read_model(str(model));abu=np.array(info[4]);abu[25]*=10**offset
 if xi is None:xi=micro(info[1],info[2],np.log10(abu[25])+12-7.50-offset)
 old=os.getcwd();os.chdir(out)
 try:
  kw={} if full else {'linelist':[str(p/'iron_curated.11')]}
  result=synple.mpsyn(str(model),(3990.,6810.),dw=.01,vmicro=xi,abu=abu,nthreads=4,**kw)
  np.savez(target,wave=result[0],flux=result[1],continuum=result[2],xi=xi,afe=np.log10(abu[25])+12)
 finally:os.chdir(old)
 return np.load(target)
if __name__=='__main__':
 model=p/'atmospheres/initial/initial.7'
 t=time.time();s=synth(model,'initial_zero');print('done',time.time()-t,float(s['afe']),float(s['xi']),flush=True)
