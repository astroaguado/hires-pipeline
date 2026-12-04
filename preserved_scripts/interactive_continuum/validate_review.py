"""Read-only real-data checks; experimental exports are made in temporary folders."""
import copy,json,tempfile,time
from pathlib import Path
import numpy as np
from astropy.io import fits
import app,review
results=[]
for obj in app.OBJECTS:
 for ccd in (1,2,3):
  d=app.get(obj,ccd);i=len(d['w'])//2;p=app.config(d['session']['orders'][i]);before=app.digest(d['src']);r=review.exposure_payload(app,obj,ccd,i,p)
  p['combination']['enabled']=True
  f=app.payload(obj,ccd,i,p);assert f['fit_error'] is None
  v=review.overview(app,obj,ccd,i,p)
  row=dict(object=obj,ccd=ccd,exposures=len(r['exposures']),overlaps=len(v['overlaps']),fit_failures=v['errors'])
  if ccd==2:
   with tempfile.TemporaryDirectory(prefix='hires_review_export_') as td:
    test=dict(d,out=Path(td),path=Path(td)/'session.json',session=copy.deepcopy(d['session']))
    for cfg in test['session']['orders']:cfg['accepted']=True
    test['session']['orders'][i]=dict(p,accepted=True)
    app.CACHE[(obj,ccd)]=test
    try:
     exported=app.export(obj,ccd)
     with fits.open(exported['file']) as hd:
      assert hd[0].header['RECOADD'] and hd[0].header['TESTONLY']
      assert all(x.verify_checksum()==1 for x in hd)
      assert np.isfinite(hd['SPECTRUM'].data['FLUX']).any()
     row['export_checksums']=True;row['max_line_area_bias']=exported['max_line_area_bias']
    finally:app.CACHE[(obj,ccd)]=d
  assert app.digest(d['src'])==before
  results.append(row);print(json.dumps(row),flush=True)
Path(__file__).with_name('review_validation.json').write_text(json.dumps(dict(timestamp=time.strftime('%Y-%m-%dT%H:%M:%S'),results=results,note='Numerical smoke checks only; no scientific approval or production writes. Temporary exports were removed.'),indent=2))
