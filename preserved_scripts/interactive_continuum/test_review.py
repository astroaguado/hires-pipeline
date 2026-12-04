import unittest,copy,json
import numpy as np
from scipy.sparse import diags
import app,review
import test_cuts

class Review(unittest.TestCase):
 def setUp(self):
  test_cuts.Cuts.setUp(self);self.oldexp=review.EXPOSURES.copy();d=self.d;rest={}
  for k in range(4):
   f=d['f'].copy();f[0,500]=100 if k==3 else 10
   rest[str(k)]={'ccd1':dict(wave=d['w'].copy(),flux=f,err=d['e'].copy(),flat=np.ones_like(f),applied_shift=0)}
  review.EXPOSURES[('83069',1)]=dict(rest=rest,rv={'exposures':{}},arm='ccd1',sources={},scaling=[])
 def tearDown(self):
  review.EXPOSURES.clear();review.EXPOSURES.update(self.oldexp);test_cuts.Cuts.tearDown(self)
 def test_rejection_masks_and_weights(self):
  p=copy.deepcopy(app.DEFAULT);p['combination']=dict(enabled=True,low=5,high=5,iterations=3,masks={'0':[[4020,4025]]},excluded=[])
  r=review.contributions(app,'83069',1,0,p)
  self.assertTrue(r['rejected'][3,500]);self.assertAlmostEqual(r['flux'][500],10)
  g=(r['w']>=4020)&(r['w']<=4025);self.assertTrue((r['weights'][0,g]==0).all());np.testing.assert_allclose(r['weights'].sum(0),1)
  g &= r['w']<4025;self.assertTrue((r['count'][g]==3).all());np.testing.assert_allclose(r['err'][g],.1/np.sqrt(3))
 def test_two_exposures_not_clipped(self):
  f=np.array([[1.,1.],[100.,1.]]);v=np.ones_like(f)
  np.testing.assert_array_equal(review.reject(f,v,np.ones_like(f,bool),3,3,10),True)
 def test_linear_gap_and_covariance(self):
  w=np.arange(10.)+4000;f=np.ones(10);e=np.ones(10);dest=w+.5
  op,valid=review.linear_operator(w,f,e,dest);cv=op@diags(e**2)@op.T
  self.assertAlmostEqual(cv[0,0],.5);self.assertAlmostEqual(cv[0,1],.25)
  f[4:6]=np.nan;op,valid=review.linear_operator(w,f,e,dest)
  self.assertFalse(valid[3:6].any())
 def test_export_recombined_and_history(self):
  p=copy.deepcopy(self.d['session']['orders'][0]);p['combination']=dict(enabled=True,reason='Reject test cosmic')
  app.save('83069',1,0,p);self.assertEqual(self.d['session']['history'][-1]['reason'],'Reject test cosmic')
  result=app.export('83069',1)
  from pathlib import Path
  provenance=json.loads((Path(result['file']).parent/'exposure_provenance.json').read_text());self.assertEqual(provenance[0]['order'],1);self.assertEqual(provenance[0]['rejected_per_exposure'][3],1)
 def test_disabled_recombination_unchanged(self):
  w,f,e,r=review.inputs(app,'83069',1,0,app.DEFAULT);np.testing.assert_array_equal(f,self.d['f'][0]);self.assertIsNone(r)
 def test_overview_overlap_precision(self):
  r=review.overview(app,'83069',1,0,self.d['session']['orders'][0]);self.assertEqual(len(r['overlaps']),1);ov=r['overlaps'][0];self.assertAlmostEqual(ov['median_precision_gain'],np.sqrt(2),places=4)
  np.testing.assert_allclose(np.array(ov['first_weight'])+ov['second_weight'],1)
 def test_covariance_used_in_final_weights(self):
  src=review.EXPOSURES[('83069',1)]
  for arms in src['rest'].values():arms['ccd1']['wave']+=.025
  p=dict(self.d['session']['orders'][0],combination={'enabled':True})
  n,r,data,ids,errors,con=review.merged(app,'83069',1,(0,p));self.assertFalse(errors)
  op=data['operators'][0];inv=diags(1/n['continuum'][0]);expected=op@inv@con[0]['cov']@inv@op.T
  np.testing.assert_allclose(data['var'][0,np.isfinite(data['var'][0])],expected.diagonal()[np.isfinite(data['var'][0])])
  expected_total=sum((diags(al)@cv@diags(al) for al,cv in zip(r['alpha'],data['covariance'])))
  np.testing.assert_allclose(r['covariance'].toarray(),expected_total.toarray(),rtol=1e-12,atol=1e-15)
if __name__=='__main__':unittest.main()
