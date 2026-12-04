import copy,json,unittest
import numpy as np
import app,lab,review,test_cuts,test_review

class Lab(unittest.TestCase):
 def setUp(self):test_review.Review.setUp(self)
 def tearDown(self):test_review.Review.tearDown(self);lab.TRIALS.clear()
 def test_snapshot_comparison_does_not_change_workspace(self):
  before=copy.deepcopy(self.d['session']);p=copy.deepcopy(before['orders'][0]);lab.capture(app,'83069',1,0,p,'A','Original');p['cuts']=[[4000,4010]];lab.capture(app,'83069',1,0,p,'B','Cut test');r=lab.compare(app,'83069',1)
  self.assertEqual(self.d['session'],before);self.assertGreater(r['difference']['pixels'],0);self.assertLess(abs(r['difference']['median']),1e-8)
 def test_coupled_fit_and_stale_guard(self):
  for i,y in [(0,8.),(1,12.)]:
   w=self.d['w'][i];self.d['session']['orders'][i].update(method='manual',windows=[dict(lo=float(w[20]),hi=float(w[40]),x=None,y=y),dict(lo=float(w[-40]),hi=float(w[-20]),x=None,y=y)])
  p=copy.deepcopy(self.d['session']['orders'][0]);before=copy.deepcopy(self.d['session']);r=lab.joint(app,'83069',1,0,1,p,[[4070,4072],[4080,4082]],3,.3)
  self.assertEqual(self.d['session'],before)
  for s in r['series']:np.testing.assert_allclose(s['after'],1,atol=.002)
  lab.apply(app,'83069',1,r['token']);self.assertFalse(any(p['accepted'] for p in self.d['session']['orders']))
  cfg=self.d['session']['orders'][0];app.fit(self.d['w'][0],self.d['f'][0],self.d['e'][0],cfg)
  cfg=copy.deepcopy(cfg);cfg['degree']+=1
  with self.assertRaisesRegex(ValueError,'stale'):app.fit(self.d['w'][0],self.d['f'][0],self.d['e'][0],cfg)
 def test_line_area_no_gap_bridging(self):
  w=np.arange(4000,4010,.1);f=np.ones_like(w)*.8;f[(w>4004)&(w<4006)]=np.nan
  area,coverage=lab.line_area(w,f,4001,4009);self.assertAlmostEqual(area,.2*coverage);self.assertLess(coverage,6.1)
 def test_sensitivity_is_read_only(self):
  before=copy.deepcopy(self.d['session']);r=lab.sensitivity(app,'83069',1,0,before['orders'][0],4020,4040,.01)
  self.assertGreater(len(r['scenarios']),3);self.assertEqual(self.d['session'],before);self.assertGreater(r['scenarios'][2]['ew'],r['scenarios'][0]['ew'])
 def test_quality_and_triage(self):
  r=lab.quality(app,'83069',1,0,self.d['session']['orders'][0]);self.assertEqual(len(r['cells']),8)
  lab.triage(app,'83069',1,0,'doubtful','Check cosmic');self.assertEqual(self.d['session']['triage']['0']['note'],'Check cosmic')
  lab.triage(app,'83069',1,0,'excluded','Bad order');self.assertFalse(self.d['session']['orders'][0]['included']);self.assertFalse(self.d['session']['orders'][0]['accepted'])
 def test_scaling_applied_to_flux_and_error(self):
  src=review.EXPOSURES[('83069',1)];src['rv']['reference_exposure']='0';src['rest']['1']['ccd1']['flux']*=.8;src['rest']['1']['ccd1']['err']*=.8
  p=self.d['session']['orders'][0];r=lab.scaling(app,'83069',1,0,p,'1',[],1,12);np.testing.assert_allclose(r['correction'],1.25,atol=1e-5)
  lab.apply(app,'83069',1,r['token']);cfg=self.d['session']['orders'][0];out=review.contributions(app,'83069',1,0,cfg);j=out['names'].index('1');np.testing.assert_allclose(out['individual'][j],10,atol=1e-5);np.testing.assert_allclose(out['var'][j],.01,atol=1e-6)
if __name__=='__main__':unittest.main()
