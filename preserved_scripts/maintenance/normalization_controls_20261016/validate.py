from pathlib import Path
import sys,json
import numpy as np
from scipy.optimize import least_squares
sys.path.insert(0,'/home/aguado/Desktop/HIRES_keck_shared')
import hires_frozen_merge as fm
root=Path('/home/aguado/Desktop/HIRES_definitivo/objects/DESI')
for obj in ['DESI_83069','9103']:
 out=next((root/obj).glob('setup*/experiments/normalization_control_20261016'));rows=json.loads((out/'report.json').read_text());checks=[]
 for row in rows:
  source=out/'inputs'/Path(row['source']).name;n=fm.normalize(source);r,data=fm.merge(n)
  base_checks=fm.line_checks(n,data,r);basebias=max((abs(x['area_bias']) for x in base_checks),default=0)
  # Fixed linear model, leave out contiguous 8-A blocks; no degree selection.
  cons=row['relative_fit'].get('constraints',[]);audit=dict(ccd=row['ccd'],baseline_max_line_area_bias=basebias,candidate_max_line_area_bias=row['max_line_area_bias'])
  if len(cons)>=12:
   count=len(n['wave']);cen=np.nanmedian(n['wave'],axis=1);span=(np.nanmax(n['wave'],axis=1)-np.nanmin(n['wave'],axis=1))/2
   A=np.zeros((len(cons),2*count));y=[];err=[];test=[]
   for q,c in enumerate(cons):
    for key,sign in [('order_a',1),('order_b',-1)]:
     i=c[key];A[q,2*i:2*i+2]=sign*np.array([1,(c['wave']-cen[i])/span[i]])
    y.append(c['log_ratio']);err.append(c['error']);test.append(int(c['wave']//8)%3==0)
   y=np.array(y);err=np.array(err);test=np.array(test);train=~test
   if test.sum()>=3 and train.sum()>=5:
    J=np.vstack([A[train]/err[train,None],np.diag(1/np.tile([.05,.03],count))]);rhs=np.r_[y[train]/err[train],np.zeros(2*count)]
    p=least_squares(lambda p:J@p-rhs,np.zeros(2*count),jac=lambda p:J.copy(),bounds=(-.12,.12),loss='soft_l1').x
    delta=[]
    for c in cons:
     v=[]
     for key in ['order_a','order_b']:
      i=c[key];v.append(np.clip(p[2*i]+p[2*i+1]*(c['wave']-cen[i])/span[i],-np.log(1.15),np.log(1.15)))
     delta.append(v[0]-v[1])
    audit.update(independent_fixed_linear_before=float(np.median(abs(y[test]))),independent_fixed_linear_after=float(np.median(abs(y[test]-np.array(delta)[test]))),test_blocks=int(test.sum()),train_blocks=int(train.sum()))
  checks.append(audit)
 (out/'validation.json').write_text(json.dumps(checks,indent=2));print(obj,json.dumps(checks),flush=True)
