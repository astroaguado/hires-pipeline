import tempfile,unittest
from pathlib import Path
import numpy as np
from astropy.io import fits
from red_orientation import correct
class Orientation(unittest.TestCase):
 def test_active_columns_only_and_no_double_flip(self):
  with tempfile.TemporaryDirectory() as td:
   p=Path(td);a=np.arange(80,dtype=np.uint16).reshape(8,10);hd=[fits.PrimaryHDU()]
   for i in range(3):
    h=fits.ImageHDU(a+i*100);h.header['DATASEC']='[3:8,1:8]';hd.append(h)
   fits.HDUList(hd).writeto(p/'raw.fits');original=(p/'raw.fits').read_bytes();correct(p/'raw.fits',p/'out.fits')
   with fits.open(p/'out.fits') as out:
    for i in [1,2]:np.testing.assert_array_equal(out[i].data,hd[i].data)
    np.testing.assert_array_equal(out[3].data[:,2:8],hd[3].data[:,2:8][:,::-1]);np.testing.assert_array_equal(out[3].data[:,:2],hd[3].data[:,:2]);np.testing.assert_array_equal(out[3].data[:,8:],hd[3].data[:,8:]);self.assertTrue(all(h.verify_checksum()==1 for h in out))
   self.assertEqual(original,(p/'raw.fits').read_bytes())
   with self.assertRaisesRegex(ValueError,'double'):correct(p/'out.fits',p/'second.fits')
if __name__=='__main__':unittest.main()
