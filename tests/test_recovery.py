import sys,unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import hires_handle_base as b
import hires_native_rv as n

def payload(w):
 w=np.asarray(w);return dict(wave=w,flux=np.ones_like(w),err=np.ones_like(w),flat=np.ones_like(w))
class Recovery(unittest.TestCase):
 def test_identical_spectra_not_clipped(self):
  a={x:{'ccd1':payload([np.linspace(4000,4060,100)])}for x in ['a','b','c']}
  c=b.coadd_aligned_spectra(a,b.build_order_coverage_table(a),'a',ccds=('ccd1',),edge_trim=0,min_valid_fraction=.2)['ccd1']
  np.testing.assert_allclose(c['flux'],1);np.testing.assert_allclose(c['err'],1/np.sqrt(3));self.assertTrue((c['nexp']==3).all())
 def test_partial_halpha_survives(self):
  p=payload([np.linspace(6500,6700,1000)]);g=(p['wave']>6555)&(p['wave']<6575);p['err'][~g]=0
  a={'a':{'ccd2':p}};c=b.coadd_aligned_spectra(a,b.build_order_coverage_table(a),'a',ccds=('ccd2',),edge_trim=0,min_valid_fraction=.6,preserve_regions=[(6550,6580)],preserve_min_pixels=30)['ccd2']
  self.assertEqual(c['wave'].shape[0],1);self.assertEqual(int((c['nexp']>0).sum()),100)
 def test_union_and_absent_reference_arm(self):
  a={'a':{'ccd1':payload([np.linspace(4000,4060,100)])},'b':{'ccd1':payload([np.linspace(3940,3995,120),np.linspace(4000,4060,120)]),'ccd3':payload([np.linspace(6600,6700,120)])}}
  c=b.coadd_with_full_coverage(a,b.build_order_coverage_table(a),'a',edge_trim=0,min_valid_fraction=.2)
  self.assertEqual(c['ccd1']['wave'].shape[0],2);self.assertEqual(c['ccd3']['wave'].shape[0],1)
 def test_native_subpixel_injection(self):
  tw=np.linspace(3890,4010,20000);tf=1-.7*np.exp(-.5*((tw-3933.66)/.2)**2)-.4*np.exp(-.5*((tw-3968.47)/.3)**2)
  w=np.linspace(3925.01,3974.99,1700);v=-287.37;f=4+.002*(w-3950)+2*np.interp(w/(1+v/n.C),tw,tf)
  p=dict(wave=w[None,:],flux=f[None,:],err=np.full((1,len(w)),.02))
  fit=n.fit(n.prepare(p,[(3925,3975)],lambda x:x,edge_trim=0),tw,tf)
  self.assertLess(abs(fit['rv']-v),.001);self.assertTrue(fit['accepted'])
 def test_mode_input(self):
  for mode in ['pixel_ccf','no_pixel_ccf','rv_native_first']:self.assertEqual(b.build_config(rv_mode=mode)['rv_mode'],mode)
  with self.assertRaises(ValueError):b.build_config(rv_mode='typo')
if __name__=='__main__':unittest.main()

class ModePrecedence(unittest.TestCase):
 def test_explicit_mode_wins_over_environment(self):
  from unittest.mock import patch
  with patch.dict('os.environ', {'HIRES_RV_MODE':'pixel_ccf'}):
   self.assertEqual(b.build_config(rv_mode='no_pixel_ccf')['rv_mode'],'no_pixel_ccf')
   self.assertEqual(b.build_config()['rv_mode'],'pixel_ccf')
