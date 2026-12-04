"""9103 aperture recovery adapted to the actual order mapping of each setup."""
from pathlib import Path
import json,sys
import numpy as np
from numpy.polynomial import chebyshev as C
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
def wave(h,k,nx):
    return np.polynomial.polynomial.polyval(np.arange(nx,dtype=float),[float(z)for z in (h[f'WV_0_{k:02}']+' '+h[f'WV_4_{k:02}']).split()])

def corrected(path,c=1):
    with fits.open(path) as h:
        a=h[c].data.astype(float);sec=h[c].header['DATASEC']
    import re
    x1,x2,y1,y2=map(int,re.findall(r'\d+',sec))
    baseline=gaussian_filter1d(np.median(a[:,-20:],axis=1),15)
    return (a-baseline[:,None])[y1-1:y2,x1-1:x2].T[::-1]

def makee_detector_mapping(flux_header, raw_extension_header):
    """Map MAKEE spectral/trace coordinates to corrected() detector coordinates.

    MAKEE crops MK_CLIP before rotation. Native green/red remove pixels from
    the END of dispersion, not symmetrically. Spatial zero changes with ec.
    """
    import re
    clip = [int(v) for v in str(flux_header['MK_CLIP']).split()]
    x1,x2,y1,y2 = map(int,re.findall(r'\d+',raw_extension_header['DATASEC']))
    sc,ec,sr,er = clip
    nx = int(flux_header['NAXIS1'])
    if er-sr+1 != nx:
        raise ValueError('Unexpected MAKEE dispersion crop; inspect geometry before extraction')
    return np.arange(nx, dtype=int) + sr-y1, x2-ec

def airvac(a):return a*(1+1e-7*(2726.43+12.288/(a*a*1e-8)+.3555/(a**4*1e-16)))

def extract(im,var,mu,rad):
    y=np.arange(im.shape[0])[:,None];dist=abs(y-mu)
    wt=np.clip(rad+.5-dist,0,1);bg=(dist>=2*rad)&(dist<3*rad);nb=bg.sum(axis=0);n=wt.sum(axis=0)
    sky=np.divide((im*bg).sum(axis=0),nb,out=np.full(im.shape[1],np.nan),where=nb>0)
    sv=np.divide((var*bg).sum(axis=0),nb**2,out=np.full(im.shape[1],np.nan),where=nb>0)
    counts=(im*wt).sum(axis=0);net=counts-n*sky;err=np.sqrt((var*wt**2).sum(axis=0)+n*n*sv)
    bad=(n<.1)|(nb<2);net[bad]=np.nan;err[bad]=np.nan
    return counts,net,err,n,sky

def run(s, root):
    R=Path(root)
    if str(fits.getheader(s['file']).get('BINNING','')).replace(' ','') not in ['2,2','2,1']:
        raise ValueError('Direct-edge recipe requires spatial binning 2 and native dispersion binning 1 or 2')
    raw_header = fits.getheader(s['file'])
    blocking_filter = any('gg475' in str(raw_header.get(key, '')).lower() for key in ['FIL1NAME', 'FIL2NAME'])
    if blocking_filter and not s.get('allow_blocked_blue_diagnostics', False):
        raise ValueError('GG475 blocks the UV: direct blue recovery requires explicit diagnostic override; it cannot restore blocked photons')
    exp=s['exposure'];w=Path(s['blue_work']) if s.get('blue_work') else R/'makee_work'/exp/'blue_full';out=R/'forced_edges'/exp;out.mkdir(parents=True,exist_ok=True)
    if (out/'model.json').exists():return json.loads((out/'model.json').read_text())
    q=json.loads((w/'quality.json').read_text())
    if not q['valid']:return None
    fs=next(w.glob('Flux-*.fits'));fh=fits.getheader(fs);nx=fh['NAXIS1'];X=np.arange(nx,dtype=float);xc=(nx-1)/2
    lam=np.array([wave(fh,k+1,nx)[nx//2] for k in range(fh['NAXIS2'])]);mfirst=int(round(np.median(lam[1:]/np.diff(lam)+np.arange(len(lam)-1))))
    from trace_geometry import final_trace_coefficients
    final_co,_=final_trace_coefficients(w,fh['NAXIS2'])
    co=[]
    for cf in final_co[:8]:
        yy=np.polynomial.polynomial.polyval(X-1024,cf)
        co.append(np.polynomial.polynomial.polyfit(X-xc,yy,3))
    tracefit=np.polynomial.polynomial.polyfit(np.arange(1,9),co,2)
    masters=R/'masters'/s['setup'];bias=corrected(masters/'master_bias_raw.fits');im=corrected(s['file'])-bias
    flat=corrected(masters/'master_flat_raw.fits')-bias;arc=corrected(masters/'master_arc_raw.fits')-bias
    assert im.shape[1]==nx
    detector_x, detector_y_offset = makee_detector_mapping(fh, fits.getheader(s['file'], 1))
    if detector_y_offset != 0 or not np.array_equal(detector_x, np.arange(nx)):
        raise ValueError('Blue direct aperture expects full native DATASEC geometry')
    offsets=[]
    for k in range(8):
        for x in range(nx//8,7*nx//8,nx//16):
            mu=np.polynomial.polynomial.polyval(x-xc,co[k]);yy=np.arange(int(mu)-5,int(mu)+7)
            if yy.min()<0 or yy.max()>=len(im):continue
            v=np.median(im[yy,x-32:x+33],axis=1);v=np.maximum(v-np.percentile(v,15),0)
            if v.sum()>10:offsets.append(float(np.sum(v*yy)/v.sum()-mu))
    offset=float(np.median(offsets)) if offsets else 0.
    if s['setup']=='venus_1x1':
        tab=np.loadtxt(R/'venus_calibration/blue_lines.csv',delimiter=',');ids=np.zeros((len(tab),6));ids[:,1:4]=tab[:,:3];ids[:,5]=tab[:,4]
    else:ids=np.loadtxt(next(w.glob('Arc*.ids')))
    m=mfirst+1-ids[:,1];mc=float(np.mean(m));ms=float(np.ptp(m)/2)
    xx=(ids[:,2]-xc)/xc;mm=(m-mc)/ms
    def fit(deg,exclude=0):
        D=C.chebvander2d(xx,mm,deg).reshape(len(ids),-1);base=(ids[:,5]>0)&(ids[:,1]>exclude);good=base.copy()
        for _ in range(6):
            cf=np.linalg.lstsq(D[good]/m[good,None],ids[good,3]/1e5,rcond=None)[0]
            res=ids[:,3]-(D@cf)*1e5/m;sig=1.4826*np.median(abs(res[good]-np.median(res[good])));new=base&(abs(res)<max(.015,5*sig))
            if np.array_equal(good,new):break
            good=new
        return cf.reshape(deg[0]+1,deg[1]+1),good,res
    candidates=[]
    for deg in [(4,2),(4,3),(5,2),(5,3),(6,3)]:
        cf,good,res=fit(deg);hold=[]
        for exclude in [1,2]:
            cv,_,_=fit(deg,exclude);v=(ids[:,1]<=exclude)&(ids[:,5]>0)
            r=ids[v,3]-C.chebval2d(xx[v],mm[v],cv)*1e5/m[v];hold.append(float(np.sqrt(np.mean(r*r))))
        candidates.append({'degree':deg,'rms_A':float(np.sqrt(np.mean(res[good]**2))),'holdout_rms_A':hold,'score':float(np.mean(hold))})
    best=min(candidates,key=lambda z:z['score']);cf,good,res=fit(best['degree']);ah=fits.getheader(next(w.glob('Arc-*.fits')))
    factor=float(np.median(wave(fh,1,nx)/airvac(wave(ah,1,nx))))
    gain=float(fits.getheader(s['file']).get('CCDGN01',2.0));readnoise=2.9
    nbias=max(1,int(fits.getheader(masters/'master_bias_raw.fits').get('NCOMBINE',1)))
    var=np.maximum(im,0)/gain+(readnoise/gain)**2*(1+1/nbias)
    hd=[fits.PrimaryHDU(header=fits.Header({'OBJECT':s['target'],'EXPOSURE':exp,'TRCOFF':offset,'WAVESTAT':'GLOBAL_EXTRAP','GAIN':gain,'RDNOISE':readnoise}))];summary=[]
    # Include entirely off-detector predictions in diagnostics, never fabricate flux.
    for rel in s.get('relative_orders', [-5,-4,-3,-2,-1,0,1,2]):
        cc=np.polynomial.polynomial.polyval(rel,tracefit);mu=np.polynomial.polynomial.polyval(X-xc,cc)+offset;order=mfirst+1-rel
        air=C.chebval2d((X-xc)/xc,np.full(nx,(order-mc)/ms),cf)*1e5/order;lam=airvac(air)*factor
        assert np.isfinite(lam).all() and (np.diff(lam)>0).all()
        cols=[fits.Column(name='WAVE',format='D',array=lam),fits.Column(name='TRACE_Y',format='D',array=mu)]
        binscale=2 if s['setup']=='venus_1x1' else 1
        for rad in [2,4,6]:
            counts,net,err,n,sky=extract(im,var,mu,rad*binscale)
            for name,z in [('COUNTS',counts),('NET',net),('ERR',err),('NPIX',n),('SKY',sky)]:cols.append(fits.Column(name=f'{name}_R{rad}',format='D',array=z))
        for name,img in [('FLAT',flat),('ARC',arc)]:
            counts,_,_,n,_=extract(img,np.ones_like(img),mu,4*binscale);cols.append(fits.Column(name=name+'_COUNTS_R4',format='D',array=counts))
        h=fits.BinTableHDU.from_columns(cols,name=f'M{order}');h.header['ECHORDER']=order;h.header['RELROW']=rel;h.header['WAVESTAT']='GLOBAL_EXTRAP';h.header['RADPIX']=4*binscale;hd.append(h)
        z=h.data;valid=np.isfinite(z['NET_R4'])&np.isfinite(z['ERR_R4'])&(z['ERR_R4']>0)
        summary.append({'order':order,'relrow':rel,'wmin':float(lam.min()),'wmax':float(lam.max()),'valid_pixels':int(valid.sum()),'valid_wmin':float(lam[valid].min()) if valid.any() else None,'median_snr':float(np.median(z['NET_R4'][valid]/z['ERR_R4'][valid])) if valid.any() else None,'min_trace_y':float(mu.min()),'max_trace_y':float(mu.max())})
    fits.HDUList(hd).writeto(out/'blue_counts_lambda.fits',overwrite=True)
    model={'exposure':exp,'setup':s['setup'],'source_blue_work':str(w.resolve()),'trace_geometry_version':2,'science_trace_offset_pixels':offset,'first_makee_physical_order':mfirst,'best_arc_fit':best,'candidates':candidates,'arc_lines':int(good.sum()),'coefficients':cf.tolist(),'m_center':mc,'m_scale':ms,'orders':summary,'readnoise_note':'Assumed 2.9 electrons as in 9103; photon gain from raw CCDGN01.'}
    (out/'model.json').write_text(json.dumps(model,indent=2)+'\n');print(exp,best,summary[:6],flush=True)
    return model

