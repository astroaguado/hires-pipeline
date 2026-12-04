import sys,runpy
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
sys.path.insert(0,'/home/aguado/Desktop/HIRES_keck_shared')
import hires_order_merge as om
old=om.match_overlaps

def anchored(data,grid):
 _,original=old(data,grid);cs=original.get('constraints',[]);n=len(data['flux']);ones=np.ones_like(data['flux']);report=dict(accepted=False,status='insufficient_overlap',constraints=cs,blocks=len(cs))
 if len(cs)<12:return ones,report
 A=np.zeros((len(cs),n));y=np.array([c['log_ratio'] for c in cs]);e=np.array([c['error'] for c in cs]);test=np.array([int(c['wave']//8)%3==0 for c in cs]);train=~test
 if min(test.sum(),train.sum())<5:return ones,report
 for q,c in enumerate(cs):A[q,c['order_a']]=1;A[q,c['order_b']]=-1
 def solve(sel):
  J=np.vstack([A[sel]/e[sel,None],np.eye(n)/.01]);rhs=np.r_[y[sel]/e[sel],np.zeros(n)]
  return least_squares(lambda p:J@p-rhs,np.zeros(n),jac=lambda p:J.copy(),bounds=(-np.log(1.02),np.log(1.02)),loss='soft_l1').x
 p=solve(train);before=float(np.median(abs(y[test])));after=float(np.median(abs(y[test]-A[test]@p)));accept=after<.9*before and before-after>.001
 report.update(accepted=bool(accept),status='validated_level_only' if accept else 'rejected_level_only',heldout_before=before,heldout_after=after,model='constant_per_order_prior_1percent_cap_2percent',validation='fixed contiguous 8A blocks, one-third withheld; no complexity search')
 if accept:ones*=np.exp(solve(np.ones(len(cs),bool)))[:,None]
 return ones,report
om.match_overlaps=anchored
script=Path(__file__).with_name('run.py').read_text().replace('normalization_control_20261016','normalization_level_control_20261016').replace('Constrained relative continuum experiment','Anchored level-only experiment')
exec(compile(script,str(Path(__file__).with_name('run.py')),'exec'))
