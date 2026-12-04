import sys,unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import hires_frozen_merge as fm
import hires_order_merge as m
class FrozenMerge(unittest.TestCase):
 def data(self,f=None):
  w=np.array([np.linspace(5000,5010,251),np.linspace(5008.013,5018.013,251)])
  if f is None:f=np.ones_like(w)
  e=np.full_like(w,.03);grid,step=m.make_grid(w)
  return w,grid,m.resample_orders(w,f,e,grid,step,method='footprint')
 def test_constant_and_covariance(self):
  w,grid,d=self.data();r=fm.combine(d);good=r['norder']>0
  np.testing.assert_allclose(r['flux'][good],1,atol=1e-12)
  np.testing.assert_allclose(r['err'][good]**2,r['covariance'].diagonal()[good],atol=1e-15)
  self.assertTrue(np.all(r['alpha']>=0));np.testing.assert_allclose(r['alpha'][:,good].sum(0),1)
 def test_gap_and_negative_flux(self):
  w,grid,d=self.data();f=-np.ones_like(w);f[:,100:120]=np.nan
  _,_,d=self.data(f);r=fm.combine(d);good=r['norder']>0
  np.testing.assert_allclose(r['flux'][good],-1,atol=1e-12)
  self.assertTrue(np.isnan(r['flux'][~good]).all());self.assertTrue((r['mask'][~good]&m.NO_DATA).all())
 def test_boundary_line_area_multiple_phases(self):
  w,grid,d=self.data();r=fm.combine(d)
  for edge in [5008.013,5010.]:
   for offset in np.linspace(-.12,.12,7):
    center=edge+offset;profile=np.exp(-.5*((w-center)/.06)**2)
    out=sum((op@profile[i])*r['alpha'][i] for i,op in enumerate(d['operators']))
    area=np.sum(out*np.gradient(grid));self.assertLess(abs(area/(.06*np.sqrt(2*np.pi))-1),.01)
 def test_covariance_monte_carlo(self):
  w,grid,d=self.data();r=fm.combine(d);g=(grid>5008.2)&(grid<5008.6);rng=np.random.default_rng(183)
  # Integrated noise of an overlap window, including off-diagonal covariance.
  coeff=[np.asarray((op.multiply(r['alpha'][i][:,None])).tocsr()[g].sum(axis=0)).ravel() for i,op in enumerate(d['operators'])]
  draws=sum(rng.normal(0,.03,(12000,len(w[i])))@c for i,c in enumerate(coeff))
  predicted=r['covariance'][g][:,g].sum();self.assertLess(abs(np.var(draws)/predicted-1),.05)
 def test_restore_archived_duplicate_groups(self):
  from astropy.io import fits
  import hires_postprocess as pp
  w=np.tile(np.linspace(5000,5001,31),(2,1));f=np.ones_like(w);f[1]*=1.2;e=np.full_like(w,.03);e[1]*=2
  ow,of,oe=pp.merge_orders(w,f,e)
  old=np.rec.fromarrays([ow,of,oe],names=['WAVE','FLUX','ERR'])
  n=dict(wave=w.copy(),flux=f*(1+1e-7),err=e*(1+1e-7),continuum=np.ones_like(w),header=fits.Header())
  restored=fm.restore_current_samples(n,old);rw,rf,re=pp.merge_orders(restored['wave'],restored['flux'],restored['err'])
  np.testing.assert_allclose(rw,ow,atol=1e-10);np.testing.assert_allclose(rf,of,atol=1e-12);np.testing.assert_allclose(re,oe,atol=1e-12)
  np.testing.assert_allclose(restored['err'][1]/restored['err'][0],2.)
if __name__=='__main__':unittest.main()
