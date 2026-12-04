import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from hires_ccf_policy import select

def run(values,loa=None):
 d={'loa_vrad':loa,'exposures':{'x':{c:dict(primary_rv=p,secondary_rv=s) for c,p,s in values}}};select(d,{});return d['exposures']['x']
class Policy(unittest.TestCase):
 def test_three_own_measurements(self):
  x=run([('ccd1',150,151),('ccd2',154,155),('ccd3',148,147)])
  self.assertEqual([x[c]['chosen_rv'] for c in x],[150,154,148])
 def test_loa_does_not_override_agreement(self):
  self.assertEqual(run([('ccd1',150,151)],loa=-200)['ccd1']['chosen_rv'],150)
 def test_disagreement_resolved_by_loa(self):
  self.assertEqual(run([('ccd1',-400,150)],loa=152)['ccd1']['chosen_rv'],150)
 def test_missing_and_bad_arms_inherit_blue(self):
  x=run([('ccd1',150,151),('ccd2',None,None),('ccd3',-300,700)])
  self.assertEqual(x['ccd2']['chosen_rv'],150);self.assertEqual(x['ccd3']['chosen_source'],'same_exposure_ccd1')
 def test_no_blue_does_not_invent_rv(self):
  x=run([('ccd1',None,None),('ccd2',150,151),('ccd3',None,None)])
  self.assertIsNone(x['ccd3']['chosen_rv']);self.assertEqual(x['ccd2']['chosen_rv'],150)
if __name__=='__main__':unittest.main()
