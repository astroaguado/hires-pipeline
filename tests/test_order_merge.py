import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
from astropy.io import fits

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import hires_order_merge as m


class OrderMerge(unittest.TestCase):
    def test_custom_mask_bits_survive_resampling(self):
        w=np.array([[5000.,5001.,5002.]])
        grid,step=m.make_grid(w)
        flags=np.array([[32,64,256]],dtype=np.uint16)
        for method in ('native_bins','footprint'):
            data=m.resample_orders(w,np.ones_like(w),np.ones_like(w),grid,step,flags=flags,method=method)
            result=m.combine_resampled(data)
            combined=np.bitwise_or.reduce(result['mask'])
            self.assertEqual(int(combined)&(32|64|256),32|64|256)

    def setUp(self):
        self.w=np.array([np.linspace(4998,5002,401),np.linspace(4998.003,5002.003,401)])
        self.grid,self.step=m.make_grid(self.w)
        self.e=np.full_like(self.w,.04)

    def merge(self,f,e=None):
        d=m.resample_orders(self.w,f,self.e if e is None else e,self.grid,self.step)
        return m.combine_resampled(d)

    def test_constant_and_analytic_inverse_variance(self):
        # Identical grids: analytic sqrt(2) gain; no redistribution ambiguity.
        w=np.tile(self.grid,(2,1));e=np.full_like(w,.04)
        d=m.resample_orders(w,np.ones_like(w),e,self.grid,self.step)
        r=m.combine_resampled(d)
        np.testing.assert_allclose(r['flux'],1,atol=1e-12)
        # Arithmetic native-pixel edges versus geometric log-grid edges differ
        # at second order in dispersion (sub-ppm here).
        np.testing.assert_allclose(r['err'][2:-2],.04/np.sqrt(2),rtol=1e-6)

    def test_gaps_and_negative_flux(self):
        f=-np.ones_like(self.w);f[:,150:250]=np.nan
        r=self.merge(f)
        g=(self.grid>4999.6)&(self.grid<5000.4)
        self.assertTrue(np.isnan(r['flux'][g]).all())
        self.assertTrue((r['mask'][g]&m.NO_DATA).all())
        np.testing.assert_allclose(r['flux'][r['norder']>0],-1)

    def test_error_weighting(self):
        w=np.tile(self.grid,(2,1));f=np.ones_like(w);f[1]=3;e=np.ones_like(w);e[1]=2
        r=m.combine_resampled(m.resample_orders(w,f,e,self.grid,self.step))
        np.testing.assert_allclose(r['flux'],1.4,rtol=1e-7)

    def test_line_conservation_grid_phases(self):
        for phase in (0,.2,.5,.8):
            center=5000+phase*.01
            f=1-.5*np.exp(-.5*((self.w-center)/.045)**2)
            r=self.merge(f);g=(self.grid>4998.1)&(self.grid<5001.9)
            a=1-r['flux'][g];w=self.grid[g];dw=np.gradient(w)
            ew=np.sum(a*dw);target=.5*np.sqrt(2*np.pi)*.045
            mu=np.sum(w*a)/sum(a);sigma=np.sqrt(sum((w-mu)**2*a)/sum(a))
            self.assertLess(abs(ew/target-1),.01)
            self.assertLess(abs(sigma/.045-1),.01)

    def test_monte_carlo_full_covariance(self):
        rng=np.random.default_rng(618)
        data=m.resample_orders(self.w,np.ones_like(self.w),self.e,self.grid,self.step)
        r=m.combine_resampled(data);g=np.arange(30,len(self.grid)-30)
        predicted=float(r['covariance'][g][:,g].sum())
        sums=[]
        for _ in range(300):
            # Reuse the same fixed linear operators, independently draw inputs.
            ff=np.array([op@(1+rng.normal(size=len(self.w[i]))*.04) for i,op in enumerate(data['operators'])])
            sums.append(np.sum((ff*r['alpha']).sum(0)[g]))
        ratio=np.std(sums,ddof=1)/np.sqrt(predicted)
        self.assertLess(abs(ratio-1),.12)

    def test_pathology_excluded_without_negative_bias(self):
        f=np.ones_like(self.w);f[0,50]=-1e29;f[0,70]=-.1
        c,ce,clean,flags,records=m.fit_continua(self.w,f,self.e)
        self.assertTrue(np.isnan(clean[0,50]))
        self.assertEqual(clean[0,70],-.1)
        np.testing.assert_allclose(c[np.isfinite(c)],1,atol=1e-8)

    def test_broad_line_preserved(self):
        w=np.linspace(4780,4930,4000)[None,:]
        c=2+.001*(w-4850)
        line=1-.6*np.exp(-.5*((w-4861.33)/5)**2)
        cf,*_=m.fit_continua(w,c*line,np.full_like(w,.01))
        g=(w>4840)&(w<4885)
        self.assertLess(np.max(abs(cf[g]/c[g]-1)),.003)

    def test_insufficient_anchors_flag(self):
        w=np.linspace(6554,6587,500)[None,:]
        c,ce,clean,flags,records=m.fit_continua(w,np.ones_like(w),np.ones_like(w)*.1)
        self.assertTrue((flags&m.CONT_WEAK).all())
        self.assertEqual(records[0]['status'],'provisional_insufficient_anchors')

    def test_overlap_correction_validated(self):
        w=np.array([np.linspace(5000,5040,1200),np.linspace(5020,5060,1200)])
        f=np.ones_like(w);f[1]*=1.08;e=np.full_like(w,.01)
        grid,step=m.make_grid(w);d=m.resample_orders(w,f,e,grid,step)
        factors,report=m.match_overlaps(d,grid)
        self.assertTrue(report['accepted'])
        self.assertLess(report['heldout_after'],.2*report['heldout_before'])

    def test_borrowed_continuum_preserves_broad_absorption(self):
        w=np.array([np.linspace(4210,4335,2000),np.linspace(4290,4360,2000),np.linspace(4315,4440,2000)])
        line=1-.6*np.exp(-.5*((w-4305)/6)**2)-.4*np.exp(-.5*((w-4340)/6)**2)
        c=np.array([2+.001*(w[0]-4300),4+.002*(w[1]-4300),3+.001*(w[2]-4300)])
        r=m.process_arrays(w,c*line,np.full_like(w,.01))
        self.assertEqual(r['order_records'][1]['status'],'overlap_transferred')
        self.assertLess(np.max(abs(r['continuum'][1]/c[1]-1)),.01)
        self.assertTrue((r['order_flags'][1]&m.CONT_TRANSFER).all())

    def test_flags_and_fits_roundtrip(self):
        exp=np.zeros_like(self.w,np.uint8);exp[0,:100]=1
        r=m.process_arrays(self.w,np.ones_like(self.w),self.e,exp)
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'test.fits';m.save_product(p,r)
            with fits.open(p,checksum=True) as hd:
                self.assertIn('REBIN_COV',hd)
                self.assertTrue(hd[1].data['EXPERIMENTAL'].any())
                self.assertIn('CONTINUUM',hd)
                self.assertTrue(np.all(np.diff(hd[1].data['WAVE'])>0))

    def test_descending_and_duplicates(self):
        d=m.resample_orders(self.w[:,::-1],np.ones_like(self.w),self.e,self.grid,self.step)
        np.testing.assert_allclose(m.combine_resampled(d)['flux'],1)
        w=self.w.copy();w[0,3]=w[0,2]
        with self.assertRaises(ValueError):m.resample_orders(w,np.ones_like(w),self.e,self.grid,self.step)

    def test_native_bins_resolution_and_area(self):
        for sigma_pixels in (1,1.5,2,3,4.5):
            for phase in (0,.25,.5,.75):
                sigma=sigma_pixels*.01
                f=1-.5*np.exp(-.5*((self.w-5000-phase*.01)/sigma)**2)
                data=m.resample_orders(self.w,f,self.e,self.grid,self.step,method='native_bins')
                r=m.combine_resampled(data);good=(r['wave']>4998.1)&(r['wave']<5001.9)&(r['norder']>0)
                x=r['wave'][good];a=1-r['flux'][good];dw=np.gradient(x)
                ew=sum(a*dw);mu=sum(x*a*dw)/ew;sd=np.sqrt(sum((x-mu)**2*a*dw)/ew)
                self.assertLess(abs(ew/(.5*np.sqrt(2*np.pi)*sigma)-1),.01)
                self.assertLess(abs(sd/sigma-1),.012 if sigma_pixels==1 else .01)
                self.assertLess(abs(mu-(5000+phase*.01)),.0002)
                self.assertEqual(r['covariance'].nnz,int((r['norder']>0).sum()))

    def test_native_bins_monte_carlo_and_no_missing_samples(self):
        rng=np.random.default_rng(512)
        data=m.resample_orders(self.w,np.ones_like(self.w),self.e,self.grid,self.step,method='native_bins')
        r=m.combine_resampled(data)
        for op in data['operators']:
            self.assertTrue(np.all(np.diff(op.tocsc().indptr)==1))
        draws=[]
        for _ in range(300):
            ff=np.array([op@(1+rng.normal(size=len(self.w[i]))*.04) for i,op in enumerate(data['operators'])])
            draws.append(np.sum((ff*r['alpha']).sum(0)[30:-30]))
        predicted=np.sqrt(np.sum(r['err'][30:-30]**2))
        self.assertLess(abs(np.std(draws,ddof=1)/predicted-1),.12)

    def test_pipeline_method_and_frame_guard(self):
        import hires_postprocess as post
        with tempfile.TemporaryDirectory() as folder:
            with self.assertRaises(ValueError):post.main(folder,folder,method='typo')
            p=Path(folder)/'target_coadd_ccd1.fits'
            fits.HDUList([fits.PrimaryHDU(),fits.ImageHDU(self.w,name='WAVE'),fits.ImageHDU(np.ones_like(self.w),name='FLUX'),fits.ImageHDU(self.e,name='ERR')]).writeto(p)
            with self.assertRaisesRegex(ValueError,'RESTFRM'):post.main(folder,folder,method='overlap')

    def test_spline_response_and_narrow_line_preservation(self):
        w=np.linspace(5000,5140,4000)[None,:]
        true=2*(1+.07*np.sin(2*np.pi*(w-5000)/75))
        line=1-.5*np.exp(-.5*((w-5070)/.12)**2)
        c,ce,clean,flags,records=m.fit_continua(w,true*line,np.full_like(w,.008))
        self.assertEqual(records[0]['continuum_model'],'spline_validated')
        g=(w>5010)&(w<5130)
        self.assertLess(np.median(abs(c[g]/true[g]-1)),.005)
        g=(w>5069)&(w<5071)
        # Use the same local inferred continuum in the EW comparison.
        normalized=true*line/c;baseline=true/c
        ew=np.trapz((baseline-normalized)[g],w[g])
        self.assertLess(abs(ew/(.5*np.sqrt(2*np.pi)*.12)-1),.01)


if __name__=='__main__':unittest.main()
