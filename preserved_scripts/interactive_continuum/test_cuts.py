import unittest,tempfile,copy,json
from pathlib import Path
import numpy as np
from astropy.io import fits
import app
class Cuts(unittest.TestCase):
 def setUp(self):
  self.tmp=tempfile.TemporaryDirectory();root=Path(self.tmp.name)
  self.old=app.CACHE.copy();w=np.array([np.linspace(4000,4100,2001),np.linspace(4060,4160,2001)])
  f=np.ones_like(w)*10;e=np.ones_like(w)*.1
  src=root/'testcoadd_ccd1.fits';fits.PrimaryHDU(f).writeto(src)
  orders=[dict(copy.deepcopy(app.DEFAULT),degree=0,accepted=True) for _ in w]
  self.d=dict(w=w,f=f,e=e,header=fits.Header(),experimental=np.zeros_like(f,dtype='uint8'),session=dict(version=1,source=str(src),source_sha256=app.digest(src),orders=orders),path=root/'session.json',out=root,src=src)
  app.CACHE[('83069',1)]=self.d
 def tearDown(self):app.CACHE.clear();app.CACHE.update(self.old);self.tmp.cleanup()
 def test_fit_exclusion_vs_science_cut(self):
  d=self.d;w,f,e=[d[k][0] for k in ['w','f','e']];p=dict(app.DEFAULT,degree=0,masks=[[4010,4015]],cuts=[[4020,4025]])
  r=app.fit(w,f,e,p);masked=(w>=4010)&(w<=4015);cut=(w>=4020)&(w<=4025)
  self.assertTrue(np.isfinite(r['norm'][masked]).all());self.assertFalse(r['keep'][masked].any())
  self.assertTrue(np.isnan(r['norm'][cut]).all() and np.isnan(r['error'][cut]).all());self.assertFalse(r['keep'][cut].any())
  np.testing.assert_array_equal(f,10)
 def test_export_gap_neighbor_and_provenance(self):
  p=dict(self.d['session']['orders'][0],cuts=[[4000,4005],[4015,4020],[4080,4085]])
  app.save('83069',1,0,p);self.assertEqual(json.loads(self.d['path'].read_text())['orders'][0]['cuts'],p['cuts'])
  result=app.export('83069',1)
  with fits.open(result['file']) as h:
   t=h['SPECTRUM'].data;w=t['WAVE'];f=t['FLUX'];n=t['NORDER']
   for lo,hi in [(4001,4004),(4016,4019)]:
    g=(w>lo)&(w<hi);self.assertTrue(g.any());self.assertTrue(np.isnan(f[g]).all());self.assertTrue((n[g]==0).all())
   g=(w>4081)&(w<4084);np.testing.assert_allclose(f[g],1,atol=1e-8);self.assertTrue((n[g]==1).all())
   self.assertTrue(h[0].header['USERCUT']);self.assertGreater(h['USER_CUT'].data.sum(),0);np.testing.assert_array_equal(h['ORDER_ID'].data,[1,2]);self.assertTrue(h[0].header['TESTONLY'])
   for x in h:self.assertEqual(x.verify_checksum(),1)
  self.assertEqual(app.digest(self.d['src']),self.d['session']['source_sha256'])
 def test_legacy_and_reversible(self):
  p=dict(app.DEFAULT);p.pop('cuts');self.assertEqual(app.config(p)['cuts'],[])
  w,f,e=[self.d[k][0] for k in ['w','f','e']]
  a=app.fit(w,f,e,p);p['cuts']=[[4000,4005]];b=app.fit(w,f,e,p);self.assertGreater(np.isnan(b['norm']).sum(),0)
  p['cuts']=[];c=app.fit(w,f,e,p);np.testing.assert_array_equal(a['norm'],c['norm'])
 def test_full_cut_not_accepted(self):
  p=dict(app.DEFAULT,cuts=[[3900,4200]],accepted=True)
  with self.assertRaisesRegex(ValueError,'Too few'):app.save('83069',1,0,p)
  p['included']=False;app.save('83069',1,0,p)
if __name__=='__main__':unittest.main()
