"""Restore pre-crossover CCD3 DATASEC column orientation; leave overscan intact."""
from pathlib import Path
import re,json,hashlib
import numpy as np
from astropy.io import fits

def correct(src,dst):
 src=Path(src);dst=Path(dst)
 if dst.exists():
  with fits.open(dst) as h:
   if not h[0].header.get('RDXFLIP'):raise ValueError('Existing file without orientation provenance')
  return
 dst.parent.mkdir(parents=True,exist_ok=True)
 with fits.open(src) as hd:
  if hd[0].header.get('RDXFLIP'):raise ValueError('Refusing double flip')
  h=fits.HDUList([x.copy() for x in hd]);x1,x2,y1,y2=map(int,re.findall(r'\d+',h[3].header['DATASEC']));assert x1<=x2 and y1<=y2
  a=h[3].data;original=a.copy();a[y1-1:y2,x1-1:x2]=original[y1-1:y2,x1-1:x2][:,::-1]
  assert np.array_equal(a[y1-1:y2,x1-1:x2][:,::-1],original[y1-1:y2,x1-1:x2]);assert np.array_equal(a[:,:x1-1],original[:,:x1-1]);assert np.array_equal(a[:,x2:],original[:,x2:])
  for i in [1,2]:assert np.array_equal(h[i].data,hd[i].data)
  h[0].header['RDXFLIP']=(True,'CCD3 DATASEC columns reversed for crossover cable');h[0].header['RDFIXVER']='20261031_v1';h[0].header.add_history('Restore legacy CCD3 orientation: reverse active columns only, retain prescan/overscan. Telescope crossover-cable notice supplied by observer. Original raw untouched.')
  h[3].header['RDXFLIP']=True;h.writeto(dst,checksum=True)
 dst.with_suffix('.provenance.json').write_text(json.dumps(dict(source=str(src.resolve()),source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),transform='CCD3 DATASEC columns reversed; all other pixels unchanged',datasec=[x1,x2,y1,y2]),indent=2))
