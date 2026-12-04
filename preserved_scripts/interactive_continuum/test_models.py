import unittest,copy
import numpy as np
import app
class Models(unittest.TestCase):
 def setUp(self):
  self.w=np.linspace(4000,4100,2001);self.e=np.full_like(self.w,.05)
 def test_old_session_is_unchanged(self):
  w=self.w;x=(w-4050)/50;c=10+x+.2*x*x;f=c-.8*np.exp(-.5*((w-4050)/.2)**2)
  p=dict(degree=3,low=1.5,high=3.,iterations=5,masks=[],included=True,accepted=False)
  keep=np.ones(len(w),bool)
  for _ in range(5):
   coeff=np.polynomial.legendre.legfit(x[keep],f[keep],3,w=1/self.e[keep]);model=np.polynomial.legendre.legval(x,coeff);z=(f-model)/self.e;center=np.median(z[keep]);s=max(1.,1.4826*np.median(abs(z[keep]-center)));new=keep&(z-center>=-1.5*s)&(z-center<=3*s)
   if new.sum()<7 or np.array_equal(new,keep):break
   keep=new
  expected=np.polynomial.legendre.legval(x,np.polynomial.legendre.legfit(x[keep],f[keep],3,w=1/self.e[keep]))
  r=app.fit(w,f,self.e,p);np.testing.assert_allclose(r['continuum'],expected,rtol=1e-13);self.assertEqual(app.config(p)['method'],'polynomial')
 def test_spline_median_does_not_smooth_science(self):
  w=self.w;x=(w-4050)/50;c=10+2*x+.4*x*x+.1*x*x*x;f=c*(1-.4*np.exp(-.5*((w-4050)/.12)**2));original=f.copy()
  p=dict(app.DEFAULT,method='spline',pieces=4,median_bin=5,masks=[[4048,4052]])
  r=app.fit(w,f,self.e,p);np.testing.assert_allclose(r['continuum'],c,rtol=2e-6)
  np.testing.assert_array_equal(f,original);np.testing.assert_allclose(r['norm'],f/r['continuum']);self.assertLess(r['norm'][1000],.601)
 def test_manual_windows_and_moved_anchors(self):
  w=self.w;f=np.full_like(w,10.);f[(w>4049)&(w<4051)]=5
  p=dict(app.DEFAULT,method='manual',windows=[dict(lo=4010,hi=4012,x=None,y=None),dict(lo=4090,hi=4092,x=None,y=None)])
  r=app.fit(w,f,self.e,p);np.testing.assert_allclose(r['continuum'],10);self.assertEqual(r['norm'][1000],.5);self.assertTrue(r['outside'][0]);self.assertFalse(r['keep'][1000]);self.assertEqual(len(r['anchors']),2)
  p['windows'][0]['y']=11.;rr=app.fit(w,f,self.e,p);self.assertGreater(rr['continuum'][1000],10);np.testing.assert_array_equal(f[(w>4049)&(w<4051)],5)
  p['windows'][0]['x']=3990
  with self.assertRaises(ValueError):app.config(p)
 def test_grow_masks_neighbors_but_keeps_flux(self):
  f=np.full_like(self.w,10.);f[1000]=20
  a=app.fit(self.w,f,self.e,dict(app.DEFAULT,degree=0,grow=0));b=app.fit(self.w,f,self.e,dict(app.DEFAULT,degree=0,grow=4))
  self.assertTrue(a['keep'][999]);self.assertFalse(b['keep'][996:1005].any());self.assertAlmostEqual(b['norm'][1000],2)
 def test_median_bins_do_not_bridge_exclusions(self):
  w=np.arange(10.);f=np.r_[np.zeros(5),np.ones(5)*100];e=np.ones(10);keep=np.ones(10,bool);keep[4:6]=False
  x,y,_=app.fitting_points(w,f,e,keep,10);np.testing.assert_array_equal(y,[0,100]);np.testing.assert_array_equal(x,[1.5,7.5])
 def test_cuts_still_apply_to_every_model(self):
  for model in ['polynomial','spline','manual']:
   p=dict(app.DEFAULT,method=model,cuts=[[4040,4045]],windows=[dict(lo=4010,hi=4012),dict(lo=4090,hi=4092)])
   r=app.fit(self.w,np.full_like(self.w,10),self.e,p);g=(self.w>=4040)&(self.w<=4045);self.assertTrue(np.isnan(r['norm'][g]).all());self.assertTrue(np.isnan(r['error'][g]).all())
if __name__=='__main__':unittest.main()
