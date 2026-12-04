import sys,unittest,tempfile
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import hires_native_rv as n
import hires_handle_base as b

class Reporting(unittest.TestCase):
 def test_local_green_measurement_survives_blue_anchor(self):
  with tempfile.TemporaryDirectory() as tmp:
   config=b.build_config(output_dir=tmp,native_rv_regions={'ccd1':[(3925,3975)],'ccd2':[(5160,5195)]},native_rv_fallback_ccds=['ccd2'])
   base=SimpleNamespace(resolve_template_spec=lambda *a,**kw:('mock',tmp,{'ccd1':'blue','ccd2':'green'}),load_ascii_template=lambda p:(np.array([3000.,7000.]),np.ones(2)),vacuum_to_air=lambda x:x)
   results=[dict(rv=rv,error_scaled=.2,accepted=True,flags=[],npix=200) for rv in (153.5,153.4,153.0,153.1)]
   with patch.object(n,'prepare',return_value=[]),patch.object(n,'fit',side_effect=results):
    detail=n.measure({'exp':{'ccd1':{},'ccd2':{},'ccd3':{}}},'exp',config,base)
   green=detail['exposures']['exp']['ccd2'];red=detail['exposures']['exp']['ccd3']
   self.assertEqual(green['primary_rv'],153.0);self.assertEqual(green['secondary_rv'],153.1)
   self.assertEqual(green['chosen_rv'],153.5);self.assertEqual(green['chosen_source'],'same_exposure_ccd1');self.assertEqual(green['measurement_status'],'accepted')
   self.assertIsNone(red['primary_rv']);self.assertEqual(red['measurement_status'],'not_requested')
   report=Path(b.write_rv_strategy_report(detail,tmp,'test')).read_text()
   self.assertIn('ccd2: primary=153.00, secondary=153.10, applied=153.50',report)
   self.assertIn('ccd3: primary=not_requested',report)
if __name__=='__main__':unittest.main()
