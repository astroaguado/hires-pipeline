import unittest,sys,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from hires_rv_overrides import adopt_loa
class Override(unittest.TestCase):
 def setUp(self):
  self.d={'exposures':{e:{c:dict(primary_rv=-280.,secondary_rv=-190.,chosen_rv=None,decision='excluded') for c in ['ccd1','ccd2','ccd3']} for e in ['a','b']},'selection_policy':'per_ccd','bad_rv_exposures':['a']};self.m=dict(vrad=-297.2626,sep_arcsec=.91,targetid=123)
 def test_all_arms_preserve_measurements_and_input(self):
  before=copy.deepcopy(self.d);r=adopt_loa(self.d,self.m,'User requested LOA')
  self.assertEqual(self.d,before)
  for arms in r['exposures'].values():
   for x in arms.values():self.assertEqual(x['chosen_rv'],-297.2626);self.assertEqual(x['primary_rv'],-280.);self.assertIsNone(x['before_loa_override']['chosen_rv']);self.assertEqual(x['chosen_source'],'user_loa')
  self.assertEqual(r['bad_rv_exposures'],[])
 def test_missing_match_or_reason_blocked(self):
  for match,reason in [(None,'user'),(dict(vrad=float('nan')),'user'),(self.m,'')]:
   with self.assertRaises(ValueError):adopt_loa(self.d,match,reason)
if __name__=='__main__':unittest.main()
