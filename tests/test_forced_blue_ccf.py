import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from hires_ccf_policy import select
class ForcedBlue(unittest.TestCase):
 def test_red_ignores_agreeing_wrong_templates(self):
  d={'exposures':{'a':{'ccd1':dict(primary_rv=-124.,secondary_rv=-123.),'ccd2':dict(primary_rv=-122.,secondary_rv=-123.),'ccd3':dict(primary_rv=590.,secondary_rv=590.)},'b':{'ccd1':dict(primary_rv=-124.,secondary_rv=400.),'ccd3':dict(primary_rv=590.,secondary_rv=590.)}}}
  r=select(d,{'rv_force_from_ccd1':['ccd3']})['exposures']
  self.assertEqual(r['a']['ccd3']['chosen_rv'],-124.)
  self.assertEqual(r['a']['ccd2']['chosen_rv'],-122.)
  self.assertEqual(r['a']['ccd3']['primary_rv'],590.)
  self.assertIsNone(r['b']['ccd3']['chosen_rv'])
  self.assertEqual(r['b']['ccd3']['decision'],'forced_blue_missing_donor')
if __name__=='__main__':unittest.main()
