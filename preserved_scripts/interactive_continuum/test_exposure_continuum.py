import copy,unittest
import numpy as np
from astropy.io import fits
import app,review,exposure_continuum as ec,test_review
class Individual(unittest.TestCase):
 def setUp(self):test_review.Review.setUp(self)
 def tearDown(self):test_review.Review.tearDown(self);ec.TRIALS.clear()
 def test_inherits_recipe_not_curve_or_anchor_heights(self):
  p=copy.deepcopy(self.d['session']['orders'][0]);w=self.d['w'][0];p.update(method='manual',windows=[dict(lo=float(w[20]),hi=float(w[40]),x=None,y=10),dict(lo=float(w[-40]),hi=float(w[-20]),x=None,y=10)],cuts=[[float(w[0]),float(w[5])]])
  r=ec.preview(app,'83069',1,0,'0',p);ec.accept(app,'83069',1,r['token'])
  src=review.EXPOSURES[('83069',1)];src['rest']['1']['ccd1']['flux']*=2;src['rest']['1']['ccd1']['err']*=2
  r=ec.preview(app,'83069',1,0,'1');self.assertIn('Inherited',r['origin']);self.assertIsNone(r['params']['windows'][0]['y']);self.assertEqual(r['params']['cuts'],p['cuts']);self.assertAlmostEqual(np.nanmedian(np.array(r['continuum'],float)),20);self.assertAlmostEqual(np.nanmedian(np.array(r['norm'],float)),1)
 def test_accept_combine_export_and_stale_input(self):
  original=copy.deepcopy(self.d['session']['orders']);r=ec.preview(app,'83069',1,0)
  with self.assertRaisesRegex(ValueError,'Review required'):ec.combine(app,'83069',1,0)
  for exp in r['exposures']:
   q=ec.preview(app,'83069',1,0,exp);ec.accept(app,'83069',1,q['token'])
  out=ec.combine(app,'83069',1,0,True);self.assertEqual(original,self.d['session']['orders']);np.testing.assert_allclose(np.array(out['flux'],float),1,atol=1e-6)
  with fits.open(out['file']) as h:self.assertTrue(h[0].header['TESTONLY']);self.assertTrue(all(x.verify_checksum()==1 for x in h))
  review.EXPOSURES[('83069',1)]['rest']['0']['ccd1']['flux']*=2
  with self.assertRaisesRegex(ValueError,'Review required'):ec.combine(app,'83069',1,0)
 def test_stale_preview_blocked(self):
  r=ec.preview(app,'83069',1,0);self.d['session']['other']=1
  with self.assertRaisesRegex(ValueError,'changed'):ec.accept(app,'83069',1,r['token'])
if __name__=='__main__':unittest.main()
