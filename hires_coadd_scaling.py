"""Smooth multiplicative throughput matching, after individual rest-frame RVs.

The flux and standard error receive the same factor. No line-scale fitting is
allowed: 12 wavelength bins and a quadratic log-ratio describe each order.
Outside the measured overlap, hold the end correction constant.
"""
import copy
import numpy as np

def scale_to_reference(spectra, preferred):
 out=copy.deepcopy(spectra); report=[]
 for ccd in sorted({c for p in spectra.values() for c in p}):
  available=[e for e in spectra if ccd in spectra[e]]
  def score(exp):
   p=spectra[exp][ccd];g=np.isfinite(p['flux'])&(p['err']>0)
   return np.nanmedian(p['flux'][g]/p['err'][g]) if g.any() else -np.inf
  ref=preferred if preferred in available else max(available,key=score)
  rp=spectra[ref][ccd]
  for exp in available:
   if exp==ref:continue
   p=spectra[exp][ccd]
   for i,w in enumerate(p['wave']):
    overlaps=[max(0,min(np.nanmax(w),np.nanmax(rw))-max(np.nanmin(w),np.nanmin(rw))) for rw in rp['wave']]
    j=int(np.argmax(overlaps));rw=rp['wave'][j];g=np.isfinite(rw)&np.isfinite(rp['flux'][j])&(rp['err'][j]>0)
    rec=dict(exposure=exp,ccd=ccd,order=i+1,reference=ref,reference_order=j+1)
    if overlaps[j]<.5*min(np.ptp(w),np.ptp(rw)) or g.sum()<40:
     report.append(dict(rec,status='no_sufficient_overlap'));continue
    rf=np.interp(w,rw[g],rp['flux'][j][g],left=np.nan,right=np.nan);re=np.interp(w,rw[g],rp['err'][j][g],left=np.nan,right=np.nan)
    f=p['flux'][i];err=p['err'][i];valid=np.isfinite(rf)&np.isfinite(f)&(err>0)&(re>0)&(f/err>3)&(rf/re>3)
    if valid.sum()<80:
     report.append(dict(rec,status='insufficient_SNR'));continue
    lo,hi=np.min(w[valid]),np.max(w[valid]);xx=[];yy=[]
    for a,b in zip(np.linspace(lo,hi,13)[:-1],np.linspace(lo,hi,13)[1:]):
     keep=valid&(w>=a)&(w<=b)
     if keep.sum()>=8:xx.append(float(np.median(w[keep])));yy.append(float(np.median(np.log(rf[keep]/f[keep]))))
    if len(xx)<5:
     report.append(dict(rec,status='insufficient_bins'));continue
    x=np.array(xx);y=np.array(yy);good=np.ones(len(x),bool)
    for _ in range(4):
     fit=np.polynomial.Polynomial.fit(x[good],y[good],2);res=y-fit(x);mad=1.4826*np.median(abs(res[good]-np.median(res[good])));candidate=abs(res)<max(.03,3*mad)
     if candidate.sum()<5:break
     good=candidate
    factor=np.exp(fit(np.clip(w,x[good].min(),x[good].max())))
    out[exp][ccd]['flux'][i]*=factor;out[exp][ccd]['err'][i]*=factor
    report.append(dict(rec,status='scaled',factor_min=float(np.nanmin(factor)),factor_max=float(np.nanmax(factor)),bins=int(good.sum()),log_ratio_rms=float(np.std(res[good]))))
 return out,report
