"""Reconstruct final MAKEE trace ordering, including insertions and deletions."""
from pathlib import Path
import re
import numpy as np

def final_trace_coefficients(work,norders):
 work=Path(work);a=np.loadtxt(next(work.glob('trace-*.dat')),skiprows=1);co=[]
 for k in np.unique(a[:,0]):
  z=a[a[:,0]==k]
  if len(z)>=4:co.append(np.polynomial.polynomial.polyfit(z[:,2]-1024,z[:,4],3))
 log=(work/'makee.log').read_text(errors='replace')if(work/'makee.log').exists()else''
 # The saved table belongs to the selected left/right side, but MAKEE merges both.
 centers=[]
 for val in sorted(float(x)for x in re.findall(r'CRow=\s*([-+0-9.]+)',log)):
  if not centers or val-centers[-1]>2:centers.append(val)
 predicted=[]
 for center in (centers if 'Both traces look OK.' in log else []):
  if co and min(abs(c[0]-center)for c in co)>8:
   ordered=sorted(co,key=lambda c:abs(c[0]-center))[:6]
   if len(ordered)>=3:
    # Fit shape versus measured spatial midpoint, fixing the missing midpoint.
    coords=np.array([c[0]for c in ordered]);model=np.polynomial.polynomial.polyfit(coords-center,np.array(ordered),2);cf=model[0];cf[0]=center;co.append(cf);predicted.append(center)
 measured=work/'measured_trace.dat'
 if measured.exists():
  lines=measured.read_text().splitlines();n=int(lines[0])
  for line in lines[1:1+n]:
   cf=np.array([float(v)for v in line.split()[:4]]);dist=np.array([abs(c[0]-cf[0])for c in co])
   if len(dist)and dist.min()<=8:co[int(dist.argmin())]=cf
   else:co.append(cf)
 co.sort(key=lambda c:c[0])
 # Background estimation removes orders before the actual extraction.
 pre=log.split('Extracting echelle order number')[0]
 for value in re.findall(r'Deleting order number\s+(\d+)',pre):
  k=int(value)-1
  if 0<=k<len(co):co.pop(k)
 if len(co)!=norders:raise ValueError(f'Final trace count {len(co)} differs from extracted {norders} in {work}')
 return np.array(co),[i+1 for i,c in enumerate(co)if any(abs(c[0]-p)<2 for p in predicted)]
