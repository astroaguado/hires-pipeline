import copy,unittest
from unittest.mock import patch
from pathlib import Path
import numpy as np
import app,review,rv_interactive as rv,test_cuts
import hires_handle_base as h

class CCF(unittest.TestCase):
 def sample(self,velocity=73.4):
  w=np.linspace(4995,5020,2500)
  def lines(x):
   return 1-.4*np.exp(-.5*((x-5000)/.10)**2)-.25*np.exp(-.5*((x-5005)/.12)**2)-.3*np.exp(-.5*((x-5010)/.08)**2)
  rest=h.vacuum_to_air(w/(1+velocity/rv.C));f=lines(rest);e=np.ones_like(f)*.01
  tw=np.linspace(4980,5030,15000);tpl={'primary':dict(w=tw,f=lines(tw)),'secondary':dict(w=tw,f=lines(tw))}
  q=dict(wave=w[None,:],flux=f[None,:],err=e[None,:]);p=rv.validate(dict(windows=[[4997,5002],[5003,5012]],exclude=[],vmin=-100,vmax=200,step=1))
  return q,p,tpl
 def test_sign_multiple_windows_and_identical_templates(self):
  q,p,t= self.sample();segments,warning=rv.prepare(app,q,0,p,t);v=np.arange(-100,201.)
  first=rv.measure_segments(segments,'primary',v);second=rv.measure_segments(segments,'secondary',v)
  self.assertAlmostEqual(first['rv'],73.4,delta=.1);self.assertEqual(first['rv'],second['rv']);self.assertIsNotNone(first['formal_error']);self.assertFalse(first['flags'])
 def test_masks_and_windows_do_not_duplicate_pixels(self):
  q,p,t=self.sample();p['windows']=[[4997,5012],[5000,5004]];p['exclude']=[[5003,5004]];segs,_=rv.prepare(app,q,0,p,t)
  x=np.concatenate([s['x'] for s in segs]);self.assertFalse(((x>=5003)&(x<=5004)).any());self.assertEqual(len(x),len(np.unique(x)))
 def test_boundary_peak_flagged(self):
  q,p,t=self.sample();segments,_=rv.prepare(app,q,0,p,t);r=rv.measure_segments(segments,'primary',np.arange(30,61.));self.assertIn('peak_at_search_boundary',r['flags'])
 def test_no_coverage_fails(self):
  q,p,t=self.sample();p['windows']=[[6000,6010]]
  with self.assertRaisesRegex(ValueError,'No common'):rv.prepare(app,q,0,p,t)
 def test_one_template_without_coverage_still_measures_other(self):
  q,p,t=self.sample();path=Path(__file__)
  for role in t:t[role].update(name=role,path=str(path),sha256=app.digest(path))
  t['secondary']['w']=t['secondary']['w']+1000
  src=dict(aligned={'exp':{'ccd1':q}},unshifted={'exp':{'ccd1':q}},arm='ccd1',sources={},rv={'exposures':{'exp':{'ccd1':{'chosen_rv':0}}}})
  with patch.object(review,'load',return_value=src),patch.object(rv,'templates',return_value=t),patch.object(app,'get',return_value={'session':{}}):
   result=rv.calculate(app,'83069',1,'exp',p)
  self.assertAlmostEqual(result['results']['primary']['rv'],73.4,delta=.1);self.assertIn('error',result['results']['secondary']);rv.TRIALS.pop(result['token'])

class Adoption(unittest.TestCase):
 def setUp(self):
  test_cuts.Cuts.setUp(self);self.oldexp=review.EXPOSURES.copy();self.oldtrials=rv.TRIALS.copy();self.oldactive=rv.ACTIVE.copy();d=self.d
  aligned={'exp':{'ccd1':dict(wave=d['w'].copy(),flux=d['f'].copy(),err=d['e'].copy(),flat=np.ones_like(d['f']),applied_shift=0)}}
  detail=dict(reference_exposure='exp',exposures={'exp':{'ccd1':dict(chosen_rv=0.)}})
  review.EXPOSURES[('83069',1)]=dict(rest=aligned,aligned=aligned,unshifted=copy.deepcopy(aligned),config={'coadd_scale_to_reference':False},rv=detail,arm='ccd1',sources={},scaling=[])
  rv.TRIALS['test']=dict(object='83069',ccd=1,exposure='exp',revision=0,sources={},settings={'pixel_ccf':True},results={'primary':dict(rv=10.,flags=[])},time='test')
 def tearDown(self):
  review.EXPOSURES.clear();review.EXPOSURES.update(self.oldexp);rv.TRIALS.clear();rv.TRIALS.update(self.oldtrials);rv.ACTIVE.clear();rv.ACTIVE.update(self.oldactive);test_cuts.Cuts.tearDown(self)
 def test_adopt_invalidate_restore_and_source_immutability(self):
  before=app.digest(self.d['src']);r=rv.adopt(app,'83069',1,'test','primary','Synthetic trial')
  self.assertEqual(r['rv'],10);self.assertTrue(all(not p['accepted'] and p['combination']['enabled'] for p in self.d['session']['orders']))
  active=rv.active(app,'83069',1,review.EXPOSURES[('83069',1)])
  np.testing.assert_allclose(active['rest']['exp']['ccd1']['wave'],h.vacuum_to_air(self.d['w']/(1+10/rv.C)))
  self.assertEqual(active['rv']['exposures']['exp']['ccd1']['chosen_rv'],10)
  with self.assertRaisesRegex(ValueError,'state changed'):rv.adopt(app,'83069',1,'test','primary','Stale')
  rv.restore(app,'83069',1,'exp');self.assertFalse(self.d['session']['rv_overrides']);self.assertEqual(app.digest(self.d['src']),before)
 def test_export_rv_header_is_current(self):
  rv.adopt(app,'83069',1,'test','primary','Synthetic trial')
  header=self.d['header'].copy();header['RV_CCD1']=999.;header['RV EXP 01 CCD1 CHO']=999.
  table,report=rv.export_metadata(app,'83069',1,header)
  self.assertEqual(header['RV_CCD1'],10.);self.assertNotIn('RV EXP 01 CCD1 CHO',header);self.assertEqual(table.data['RV'][0],10.);self.assertEqual(report['exposures'][0]['rv'],10.)
 def test_pixel_off_uses_unshifted_exposure(self):
  src=review.EXPOSURES[('83069',1)];src['unshifted']['exp']['ccd1']['flux']+=2
  rv.TRIALS['test']['settings']['pixel_ccf']=False
  rv.adopt(app,'83069',1,'test','primary','Pixel-off trial')
  data=rv.active(app,'83069',1,src)
  np.testing.assert_array_equal(data['rest']['exp']['ccd1']['flux'],self.d['f']+2)
 def test_reason_required_and_wrong_context_rejected(self):
  with self.assertRaises(ValueError):rv.adopt(app,'83069',1,'test','primary','')
  with self.assertRaises(ValueError):rv.adopt(app,'9103',1,'test','primary','Wrong object')
 def test_cannot_disable_recombination_with_active_rv(self):
  rv.adopt(app,'83069',1,'test','primary','Synthetic trial')
  with self.assertRaisesRegex(ValueError,'require CCD recombination'):app.save('83069',1,0,app.DEFAULT)
if __name__=='__main__':unittest.main()
