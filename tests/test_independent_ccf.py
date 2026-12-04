import sys,unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import hires_handle_base as b
class IndependentCCF(unittest.TestCase):
 def test_each_arm_uses_own_rv_and_bad_arm_has_no_donor(self):
  d={'exposures':{'x':{c:dict(primary_rv=a,secondary_rv=z) for c,a,z in [('ccd1',150.,151.),('ccd2',155.,154.),('ccd3',300.,100.)]}}}
  b.select_individual_rvs(d,{'rv_independent_ccds':True})
  payload={k:dict(wave=np.array([5000.]),flux=np.ones(1),err=np.ones(1),flat=np.ones(1)) for k in ['ccd1','ccd2','ccd3']}
  out=b.apply_individual_rv_corrections_to_aligned({'x':payload},d)['x']
  self.assertEqual(set(out),{'ccd1','ccd2'})
  for c,rv in [('ccd1',150.),('ccd2',155.)]:
   self.assertEqual(out[c]['applied_rv'],rv)
   np.testing.assert_allclose(out[c]['wave'],b.vacuum_to_air(np.array([5000.])/(1+rv/299792.458)))
 def test_ccf_recovers_known_doppler_shift(self):
  w=np.exp(np.linspace(np.log(3925.),np.log(3975.),6000));model=lambda x:1-.6*np.exp(-.5*((x-3933.66)/.18)**2)-.4*np.exp(-.5*((x-3968.47)/.20)**2)
  rv=b.measure_rv_ccf(w,model(w/(1+153/299792.458)),w,model(w))
  self.assertLess(abs(rv-153),1.5)
if __name__=='__main__':unittest.main()
