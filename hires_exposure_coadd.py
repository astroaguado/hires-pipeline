"""Experimental exposure rejection, before order normalization/merging.

No flux sign cut. Compare each exposure with an unweighted leave-one-out median;
its uncertainty includes the other exposures' quoted noise. A severely damaged
order is excluded only where at least three independent peers support the test.
Keep the useful rest of the exposure. Variances remain the original scaled ones.
"""
import warnings
import numpy as np

def quiet_median(a,axis=0):
 with warnings.catch_warnings():
  warnings.simplefilter('ignore',RuntimeWarning);return np.nanmedian(a,axis=axis)

def consensus(flux,err,valid):
 center=np.full_like(flux,np.nan);sigma=center.copy();support=np.zeros(flux.shape,int)
 for i in range(len(flux)):
  use=valid.copy();use[i]=False;n=use.sum(0);ref=quiet_median(np.where(use,flux,np.nan));variance=quiet_median(np.where(use,err**2,np.nan))
  # Asymptotic median uncertainty, conservative relative to a weighted mean.
  rv=np.divide(np.pi/2*variance,n,out=np.full_like(variance,np.nan),where=n>0)
  center[i]=ref;sigma[i]=np.sqrt(err[i]**2+rv);support[i]=n
 return center,sigma,support

def combine(flux,err,mode='robust',sigma_clip=5.,order_bad_fraction=.2,min_order_pixels=200):
 flux=np.asarray(flux,float);err=np.asarray(err,float)
 valid=np.isfinite(flux)&np.isfinite(err)&(err>0);keep=valid.copy();reason=np.zeros(flux.shape,np.uint8);order_records=[]
 if mode=='legacy2':
  med=quiet_median(np.where(valid,flux,np.nan));mad=1.4826*quiet_median(abs(np.where(valid,flux,np.nan)-med));apply=(valid.sum(0)>=3)&(mad>0)
  reject=valid&apply&(abs(flux-med)>2*mad);keep[reject]=False;reason[reject]=1
 elif mode in ['pixel5','robust']:
  if mode=='robust':
   center,sigma,support=consensus(flux,err,keep);z=(flux-center)/sigma
   for i in range(len(flux)):
    for j in range(flux.shape[1]):
     supported=valid[i,j]&(support[i,j]>=3)&np.isfinite(z[i,j]);n=int(supported.sum());fraction=float(np.mean(abs(z[i,j,supported])>sigma_clip)) if n else 0
     if n>=min_order_pixels and fraction>=order_bad_fraction:
      # Reject the order's supported region; retain unique coverage explicitly.
      keep[i,j,supported]=False;reason[i,j,supported]=2
      order_records.append(dict(exposure_index=i,order_index=j,supported_pixels=n,bad_fraction=fraction))
  for _ in range(2):
   center,sigma,support=consensus(flux,err,keep);reject=keep&(support>=3)&(abs(flux-center)>sigma_clip*sigma)
   if not reject.any():break
   keep[reject]=False;reason[reject]=1
 elif mode!='none':raise ValueError(mode)
 iv=np.divide(1,err**2,out=np.zeros_like(err),where=keep);den=iv.sum(0)
 out=np.divide(np.sum(np.where(keep,flux,0)*iv,axis=0),den,out=np.full_like(den,np.nan),where=den>0)
 oe=np.sqrt(np.divide(1,den,out=np.full_like(den,np.nan),where=den>0))
 return dict(flux=out,err=oe,nexp=keep.sum(0),nreject=(valid&~keep).sum(0),keep=keep,reason=reason,order_records=order_records,alpha=np.divide(iv,den,out=np.zeros_like(iv),where=den>0))
