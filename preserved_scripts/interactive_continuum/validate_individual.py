"""Real-data acceptance/export in temporary workspaces only."""
import copy,tempfile,json
from pathlib import Path
import app,exposure_continuum as ec
from astropy.io import fits
for obj in ['83069','9103']:
 d=app.get(obj,1);before=app.digest(d['src']);session_before=d['path'].read_bytes() if d['path'].exists() else None
 with tempfile.TemporaryDirectory() as td:
  test=dict(d,session=copy.deepcopy(d['session']),path=Path(td)/'session.json',out=Path(td));app.CACHE[(obj,1)]=test
  try:
   r=ec.preview(app,obj,1,15);reference=r['reference']
   for exp in r['exposures']:
    q=ec.preview(app,obj,1,15,exp,reference=reference)
    assert q['error'] is None,(obj,exp,q['error'])
    ec.accept(app,obj,1,q['token'])
   out=ec.combine(app,obj,1,15,True)
   with fits.open(out['file']) as hd:assert hd[0].header['TESTONLY'] and all(x.verify_checksum()==1 for x in hd)
   assert app.digest(d['src'])==before
   assert (d['path'].read_bytes() if d['path'].exists() else None)==session_before
   print(json.dumps(dict(object=obj,exposures=len(r['exposures']),order=16,temporary_export=True,unchanged=True)),flush=True)
  finally:app.CACHE[(obj,1)]=d
