import sys,unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from hires_handle_base import mask_placeholder_orders
class PlaceholderOrders(unittest.TestCase):
 def test_only_whole_joint_zero_rows_are_missing(self):
  f=np.array([[0.,0.,0.],[0.,0.,0.],[-1.,0.,1.],[0.,0.,1.]])
  flat=np.array([[0.,0.,0.],[1.,1.,1.],[0.,1.,2.],[0.,0.,1.]])
  err=np.ones_like(f)
  a,b,c,m=mask_placeholder_orders(f,err,flat)
  np.testing.assert_array_equal(m,[True,False,False,False])
  self.assertTrue(np.isnan(a[0]).all() and np.isnan(b[0]).all() and np.isnan(c[0]).all())
  np.testing.assert_array_equal(a[1:],f[1:]);np.testing.assert_array_equal(b[1:],err[1:])
  self.assertTrue(np.isfinite(f).all())
if __name__=='__main__':unittest.main()
