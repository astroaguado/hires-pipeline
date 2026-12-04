import sys,tempfile,copy,json
from pathlib import Path
sys.path.insert(0,'/home/aguado/Desktop/HIRES_definitivo/scripts/interactive_continuum')
import app,review,rv_interactive as rv
from astropy.io import fits
results=[]
for obj in ['83069','9103']:
 ccd=1;d=app.get(obj,ccd);before=app.digest(d['src']);src=review.load(app,obj,ccd);exp=src['rv']['reference_exposure'];o=rv.overview(app,obj,ccd,exp)
 with tempfile.TemporaryDirectory(prefix='hires_rv_adoption_') as td:
  test=dict(d,session=copy.deepcopy(d['session']),path=Path(td)/'session.json',out=Path(td));app.CACHE[(obj,ccd)]=test
  try:
   r=rv.calculate(app,obj,ccd,exp,dict(windows=o['windows'],vmin=o['base_rv']-100,vmax=o['base_rv']+100,step=2,pixel_ccf=True))
   adopted=rv.adopt(app,obj,ccd,r['token'],'primary','Temporary integration test')
   n,merged,data,ids,errors,con=review.merged(app,obj,ccd)
   assert all(not cfg['accepted'] for cfg in test['session']['orders'])
   for item in con:
    meta=next(x for x in item['metadata'] if x['exposure']==exp);assert meta['chosen_rv']==adopted['rv']
   assert app.digest(d['src'])==before
   for i,cfg in enumerate(test['session']['orders']):
    cfg['accepted']=True
    if any(x['order']==i+1 for x in errors):cfg['included']=False
   product=app.export(obj,ccd)
   with fits.open(product['file']) as hd:
    assert hd[0].header['RVEDIT'] and hd[0].header['TESTONLY']
    record=next(x for x in hd['RV_APPLIED'].data if x['EXPOSURE']==exp)
    assert record['RV']==adopted['rv']
    assert all(x.verify_checksum()==1 for x in hd)
   results.append(dict(object=obj,adopted=adopted['rv'],temporary_export=True,max_line_area_bias=product['max_line_area_bias'],flagged_continua=errors))
   rv.restore(app,obj,ccd,exp)
   assert not test['session']['rv_overrides']
   print(json.dumps(dict(object=obj,adopted=adopted['rv'],orders=len(ids),flagged=errors,production_unchanged=True)),flush=True)
  finally:app.CACHE[(obj,ccd)]=d

Path(__file__).with_name('rv_validation.json').write_text(json.dumps(dict(results=results,note='Temporary sessions/exports only; review flags are not scientific approval.'),indent=2))
