import os
"""Expand laboratory HFS lists, with explicit terrestrial isotopic fractions."""
from pathlib import Path
import numpy as np,json
p=Path(os.environ.get('HIRES_ANALYSIS_DIR',Path(__file__).parent));root=Path('/home/aguado/linemake-master/mooglists')
dt=np.dtype([('n','<i4'),('f','<f8',(10,)),('j','<i4',(7,)),('n2','<i4')])
def run():
 a=np.fromfile(p/'background_curated.11',dtype=dt);keep=np.ones(len(a),bool);extra=[];report=[]
 isotope={56:{130:.00106,132:.00101,134:.02417,135:.06592,136:.07854,137:.11232,138:.71698},63:{151:.4781,153:.5219},57:{139:1},21:{45:1},23:{51:1},25:{55:1},27:{59:1}}
 for sp in ['scII','vI','mnI','coI','baII','laII','euII']:
  path=root/(sp+'.mooghfs')
  if not path.exists():continue
  groups=[];head=None;rows=[]
  for line in path.read_text().splitlines():
   t=line.split()
   if len(t)<4:continue
   try:w,code,ep,gf=map(float,t[:4])
   except ValueError:continue
   if w<0:
    if head is not None:groups.append((head,rows))
    head=(abs(w),code,ep,gf);rows=[]
   else:rows.append((w,code,ep,gf))
  if head:groups.append((head,rows))
  for (w,code,ep,gf),rows in groups:
   if not 3550<w<8000 or not rows:continue
   z=int(code);stage=int(round((code-z)*10));species=z+stage/100
   ix=np.flatnonzero((abs(a['f'][:,0]*10-w)<.25)&(abs(a['f'][:,1]-species)<.001)&(abs(np.minimum(a['f'][:,3],a['f'][:,5])/8065.544005-ep)<.04))
   if not len(ix):continue
   k=ix[np.argmin(abs(a['f'][ix,0]*10-w))];template=a[k].copy();components=[]
   for ww,cc,ee,gg in rows:
    mass=int(round((cc-(z+stage/10))*10000));fraction=isotope.get(z,{}).get(mass,1. if len({int(round((r[1]-(z+stage/10))*10000)) for r in rows})==1 else 0.)
    if fraction<=0:continue
    b=template.copy();b['f'][0]=ww/10;b['f'][2]=gg+np.log10(fraction);de=ee*8065.544005-min(b['f'][3],b['f'][5]);b['f'][3]+=de;b['f'][5]+=de;components.append(b)
   if not components:continue
   total=np.log10(sum(10**b['f'][2] for b in components));correction=gf-total
   for b in components:b['f'][2]+=correction
   keep[ix]=False;extra.extend(components);report.append(dict(species=sp,lambda_A=w,components=len(components),loggf=gf,total_loggf_before_rescale=float(total),normalization_dex=float(correction)))
 out=np.concatenate([a[keep],np.array(extra,dtype=dt)]);out=out[np.argsort(out['f'][:,0])];out.tofile(p/'background_hfs.11');(p/'background_hfs.00').write_text(f"{len(out)}\n{out['f'][0,0]}\n{out['f'][-1,0]}\n");(p/'hfs_provenance.json').write_text(json.dumps(report,indent=2));print('HFS groups',len(report))
if __name__=='__main__':run()
