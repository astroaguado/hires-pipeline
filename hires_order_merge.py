"""Flux-conserving echelle merge and overlap-constrained stellar continuum.

Independent implementation of inverse-variance merging (ESO UVES MERGE_OPTIMAL)
and smooth overlap scaling (UVES_popler/PypeIt). No wavelength/RV transformations.
The sparse pixel-footprint operator propagates the complete NEW covariance;
covariance inherited from input coadds is unknown and explicitly documented.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.sparse import csr_matrix, diags
from scipy.optimize import least_squares
from scipy.interpolate import UnivariateSpline, BSpline

VERSION = '1.3.1'
SOURCE_SHA256 = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
# Broad windows include air/vacuum offsets. Wavelengths must already be at rest.
PROTECTED = ((3870, 3905), (3918, 3985), (4070, 4135), (4280, 4370),
             (4830, 4895), (6530, 6600), (6860, 6960), (7580, 7700))
NO_DATA, CONT_EXTRAP, CONT_WEAK, OVERLAP_TENSION, CONT_TRANSFER = 1, 2, 4, 8, 16


def continuum_mask(wave, regions=PROTECTED):
    good = np.isfinite(wave)
    for lo, hi in regions:
        good &= (wave < lo) | (wave > hi)
    return good


def fit_continua(wave, flux, err, degree=2, bins=32):
    """Robust binned anchors, with errors, broad-line protection and no edge cut.

    Medians include negative measurements: a positive-pixel cut would bias weak
    spectra. Only manifest >100x order-scale artifacts are excluded from science.
    Insufficient anchors retain a positive provisional level, marked CONT_WEAK.
    Continuum errors describe the fit, not unknown stellar/model systematics.
    """
    cont = np.full_like(flux, np.nan, dtype=float)
    cerr = cont.copy()
    clean = np.asarray(flux, float).copy()
    flags = np.zeros(flux.shape, np.uint16)
    records = []
    for i, (w, f, e) in enumerate(zip(wave, flux, err)):
        valid = np.isfinite(w) & (w > 0) & np.isfinite(f) & np.isfinite(e) & (e > 0)
        rec = dict(order=i, status='no_data', anchors=0, artifacts=0)
        if valid.sum() < 8:
            records.append(rec)
            continue
        scale = max(np.median(np.abs(f[valid])), np.median(e[valid]), 1e-30)
        artifact = valid & (np.abs(f) > 100 * scale) & (np.abs(f) > 50 * e)
        clean[i, artifact] = np.nan
        valid &= ~artifact
        rec['artifacts'] = int(artifact.sum())
        if valid.sum() < 8:
            records.append(rec)
            continue
        lo, hi = np.min(w[valid]), np.max(w[valid])
        if hi <= lo:
            records.append(rec)
            continue
        x = 2 * (w - lo) / (hi - lo) - 1
        fitgood = valid & continuum_mask(w)
        anchors = []
        for a, b in zip(np.linspace(-1, 1, bins+1)[:-1], np.linspace(-1, 1, bins+1)[1:]):
            sel = fitgood & (x >= a) & (x <= b)
            if sel.sum() < 8:
                continue
            y = np.median(f[sel])
            if y <= 0:
                continue
            scatter = 1.4826 * np.median(np.abs(f[sel] - y))
            uncertainty = 1.2533 * max(scatter, np.median(e[sel])) / np.sqrt(sel.sum())
            anchors.append((np.median(x[sel]), y, max(uncertainty, 1e-6*scale)))
        aa = np.asarray(anchors)
        rec['anchors'] = len(anchors)
        provisional = np.median(f[valid])
        if len(anchors) < 6 or np.ptp(aa[:, 0]) < .7:
            if provisional > 0:
                cont[i, valid] = provisional
                cerr[i, valid] = provisional * .25
                flags[i, valid] |= CONT_WEAK
                rec['status'] = 'provisional_insufficient_anchors'
            records.append(rec)
            continue
        ax, ay, ae = aa.T
        # Fit in flux, not log flux: avoid log-noise bias.
        design = np.polynomial.legendre.legvander(ax, degree)
        keep = np.ones(len(ax), bool)
        for _ in range(6):
            weight = 1 / np.maximum(ae, np.median(ae))
            matrix = design[keep] * weight[keep, None]
            coef = np.linalg.lstsq(matrix, ay[keep] * weight[keep], rcond=None)[0]
            residual = ay - design @ coef
            scatter = max(1.4826*np.median(np.abs(residual[keep]-np.median(residual[keep]))), np.median(ae))
            candidate = (residual > -2.5*scatter) & (residual < 3.5*scatter)
            if candidate.sum() < degree+4 or np.array_equal(candidate, keep):
                break
            keep = candidate
        # Refit final mask (including a change on the last iteration).
        matrix = design[keep] * weight[keep, None]
        coef = np.linalg.lstsq(matrix, ay[keep]*weight[keep], rcond=None)[0]
        model = np.polynomial.legendre.legvander(x, degree)
        values = model @ coef
        cov = np.linalg.pinv(matrix.T @ matrix)
        chi = np.sum(((ay[keep]-design[keep]@coef)*weight[keep])**2) / max(1,keep.sum()-degree-1)
        cov *= max(1., chi)
        errors = np.sqrt(np.maximum(0, np.einsum('ij,jk,ik->i',model,cov,model)))
        rec['continuum_model']='legendre2' if degree==2 else f'legendre{degree}'
        # A quadratic cannot represent all blaze residuals. Admit a smooth cubic
        # spline only when it predicts alternate anchors better; cap its knot
        # count so that it cannot fit native line profiles or pixel noise.
        if keep.sum()>=14:
            sx,sy,se=ax[keep],ay[keep],np.maximum(ae[keep],np.median(ae))
            train=np.arange(len(sx))%2==0
            test=(~train)&(sx>sx[train].min())&(sx<sx[train].max())
            def spline(xx,yy,ee):
                smoothing=len(xx)
                for _ in range(12):
                    fit=UnivariateSpline(xx,yy,w=1/ee,k=3,s=smoothing)
                    if len(fit.get_knots())<=min(10,max(4,len(xx)//2)):break
                    smoothing*=2
                return fit
            if test.sum()>=5:
                trial=spline(sx[train],sy[train],se[train])
                poly=np.polynomial.Legendre.fit(sx[train],sy[train],degree,w=1/se[train])
                before=np.median(abs((sy[test]-poly(sx[test]))/se[test]))
                after=np.median(abs((sy[test]-trial(sx[test]))/se[test]))
                rec.update(continuum_cv_polynomial=float(before),continuum_cv_spline=float(after))
                if after<.8*before and before>1.5:
                    smooth=spline(sx,sy,se)
                    candidate=smooth(np.where(np.isfinite(x),x,0))
                    if np.all(candidate[valid]>.1*np.median(sy)):
                        values=candidate
                        knots=smooth.get_knots();t=np.r_[np.repeat(knots[0],3),knots,np.repeat(knots[-1],3)]
                        B=BSpline.design_matrix(sx,t,3,extrapolate=True).toarray()
                        Bx=BSpline.design_matrix(np.where(np.isfinite(x),x,0),t,3,extrapolate=True).toarray()
                        covariance=np.linalg.pinv((B/se[:,None]).T@(B/se[:,None]))
                        errors=np.sqrt(np.maximum(0,np.einsum('ij,jk,ik->i',Bx,covariance,Bx)))
                        errors=np.maximum(errors,.002*values)
                        rec['continuum_model']='spline_validated'
        support = (x >= ax[keep].min()) & (x <= ax[keep].max())
        # Unsafe extrapolation cannot silently produce a near-zero divisor.
        badmodel = ~np.isfinite(values) | (values < .1*np.median(ay[keep]))
        values[badmodel] = np.interp(x[badmodel], ax[keep], ay[keep])
        errors[badmodel] = np.maximum(errors[badmodel], .25*values[badmodel])
        flags[i, valid & ~support] |= CONT_EXTRAP
        flags[i, valid & badmodel] |= CONT_WEAK
        cont[i, valid], cerr[i, valid] = values[valid], errors[valid]
        rec.update(status='fitted', anchors=int(keep.sum()), extrapolated=int((valid & ~support).sum()))
        records.append(rec)
    return cont, cerr, clean, flags, records


def make_grid(wave, velocity_step=None):
    differences = []
    for row in wave:
        z = np.sort(np.unique(row[np.isfinite(row) & (row > 0)]))
        d = np.diff(np.log(z))
        if len(d):
            differences.append(np.median(d[d > 0]))
    if not differences:
        raise ValueError('No valid wavelength intervals')
    step = float(np.median(differences) if velocity_step is None else velocity_step/299792.458)
    if not np.isfinite(step) or step <= 0:
        raise ValueError('Invalid wavelength step')
    valid = wave[np.isfinite(wave) & (wave > 0)]
    start, end = np.log(valid.min()), np.log(valid.max())
    size = int(np.ceil((end-start)/step))+1
    if size > 2000000:
        raise ValueError('Unreasonable output grid; inspect wavelength calibration')
    return np.exp(start + step*np.arange(size)), step


def footprint_operator(wave, valid, grid, step):
    """Piecewise-constant pixel density integrated over physical bin overlaps.

    Gaps are never treated as wide pixels. Duplicate wavelengths are rejected.
    Wavelength ordering may be ascending or descending.
    """
    ids = np.flatnonzero(np.isfinite(wave) & (wave > 0))
    ids = ids[np.argsort(wave[ids])]
    if len(ids) < 2:
        return csr_matrix((len(grid), len(wave))), np.zeros(len(grid))
    x = wave[ids]
    dx = np.diff(x)
    if np.any(dx <= 0):
        raise ValueError('Duplicate wavelength samples within an order')
    typical = np.median(dx)
    left = x - np.minimum(np.r_[dx[0], dx], 1.5*typical)/2
    right = x + np.minimum(np.r_[dx, dx[-1]], 1.5*typical)/2
    edges = np.exp(np.log(grid[0]) + step*(np.arange(len(grid)+1)-.5))
    rows, cols, values = [], [], []
    for k, a, b in zip(ids, left, right):
        if not valid[k]:
            continue
        first = max(0, np.searchsorted(edges,a,side='right')-1)
        last = min(len(grid)-1, np.searchsorted(edges,b,side='left'))
        for q in range(first,last+1):
            length = min(b, edges[q+1])-max(a, edges[q])
            if length > 0:
                rows.append(q); cols.append(k); values.append(length/(edges[q+1]-edges[q]))
    matrix = csr_matrix((values,(rows,cols)),shape=(len(grid),len(wave)))
    coverage = np.asarray(matrix.sum(axis=1)).ravel()
    matrix = diags(np.divide(1,coverage,out=np.zeros_like(coverage),where=coverage>0)) @ matrix
    return matrix.tocsr(), coverage


def resample_orders(wave, flux, err, grid, step, flags=None, experimental=None, method='footprint'):
    if method not in ('footprint','native_bins'):
        raise ValueError('Unknown resampling method')
    n, m = len(wave), len(grid)
    ff = np.full((n,m),np.nan); vv=ff.copy()
    coverage=np.zeros((n,m)); masks=np.zeros((n,m),np.uint16); exp=np.zeros((n,m),np.uint8)
    covariances=[]; operators=[]; centers=np.tile(grid,(n,1))
    for i in range(n):
        valid=np.isfinite(flux[i]) & np.isfinite(err[i]) & (err[i]>0)
        if method=='footprint':
            op,covg=footprint_operator(wave[i],valid,grid,step)
        else:
            valid &= np.isfinite(wave[i])&(wave[i]>0)
            ids=np.flatnonzero(valid)
            if len(np.unique(wave[i,ids])) != len(ids):
                raise ValueError('Duplicate wavelength samples within an order')
            bins=np.floor((np.log(wave[i,ids])-np.log(grid[0]))/step+.5).astype(int)
            inside=(bins>=0)&(bins<m);ids=ids[inside];bins=bins[inside]
            weights=1/err[i,ids]**2
            denom=np.bincount(bins,weights=weights,minlength=m)
            op=csr_matrix((weights/denom[bins],(bins,ids)),shape=(m,wave.shape[1]))
            covg=(denom>0).astype(float)
            centers[i,covg>0]=(op@np.nan_to_num(wave[i]))[covg>0]
        operators.append(op); coverage[i]=covg
        good=covg>1e-8
        ff[i,good]=(op@np.where(valid,flux[i],0))[good]
        cov=(op@diags(np.where(valid,err[i]**2,0))@op.T).tocsr()
        vv[i,good]=cov.diagonal()[good];covariances.append(cov)
        if flags is not None:
            # Preserve all declared uint16 flags, including downstream
            # response/edge flags; dropping unknown bits loses provenance.
            for bit in (1 << k for k in range(16)):
                masks[i,(op@((flags[i]&bit)>0).astype(float))>0] |= bit
        if experimental is not None:
            exp[i,(op@(experimental[i]>0).astype(float))>0]=1
    return dict(flux=ff,var=vv,coverage=coverage,flags=masks,experimental=exp,
                covariance=covariances,operators=operators,centers=centers,grid=grid,method=method)


def transfer_continua(wave,clean,err,cont,ce,flags,records,grid,step):
    """Borrow spectral shape ONLY from independently anchored adjacent orders.

    A weak order is fitted as raw_flux = smooth_continuum * reference_spectrum.
    This can use an absorption line as a relative constraint without mistaking
    it for continuum. No chained borrowing; inadequate wavelength leverage stays
    provisional. Fits are evaluated on disjoint 32-pixel blocks before adoption.
    """
    raw=resample_orders(wave,clean,err,grid,step)
    normalized=resample_orders(wave,clean/cont,err/cont,grid,step,flags)
    reliable=np.array([z['status']=='fitted' for z in records])
    for i,rec in enumerate(records):
        if rec['status']!='provisional_insufficient_anchors':continue
        others=reliable.copy();others[i]=False
        if not others.any():continue
        ff=normalized['flux'][others];vv=normalized['var'][others]
        ok=np.isfinite(ff+vv)&(vv>0)&((normalized['flags'][others]&CONT_WEAK)==0)
        weights=np.divide(1,vv,out=np.zeros_like(vv),where=ok)
        den=weights.sum(0)
        ref=np.divide(np.sum(np.where(ok,ff,0)*weights,axis=0),den,out=np.full(len(grid),np.nan),where=den>0)
        valid=np.isfinite(wave[i])&np.isfinite(clean[i])&np.isfinite(err[i])&(err[i]>0)
        if valid.sum()<50:continue
        lo,hi=wave[i,valid].min(),wave[i,valid].max()
        x=2*(grid-lo)/(hi-lo)-1
        use=np.isfinite(raw['flux'][i]+ref)&(ref>.25)&(ref<1.5)&(raw['coverage'][i]>.95)&(den>0)
        if use.sum()<160 or np.ptp(grid[use])<.45*(hi-lo):continue
        bins=[]
        for block in np.unique(np.flatnonzero(use)//32):
            ix=np.flatnonzero(use & (np.arange(len(grid))//32==block))
            if len(ix)<12:continue
            r=raw['flux'][i,ix];reference=ref[ix]
            val=np.median(r)/np.median(reference)
            if val<=0:continue
            sig=max(np.sqrt(np.median(raw['var'][i,ix]))/np.median(reference),1.4826*np.median(abs(r/reference-val)))/np.sqrt(len(ix))
            bins.append((np.median(x[ix]),val,max(sig,.005*val),int(block%2)))
        if len(bins)<8:continue
        a,y,e,fold=np.asarray(bins).T;train=fold==0;test=~train
        if min(train.sum(),test.sum())<3:continue
        A=np.polynomial.legendre.legvander(a,1)
        def fit(g):
            p=np.linalg.lstsq(A[g]/e[g,None],y[g]/e[g],rcond=None)[0]
            return least_squares(lambda q:(A[g]@q-y[g])/e[g],p,loss='soft_l1').x
        p=fit(train);res=(A[test]@p-y[test])/e[test]
        if np.median(abs(res))>3:continue
        p=fit(np.ones(len(a),bool))
        xx=2*(wave[i]-lo)/(hi-lo)-1
        model=np.polynomial.legendre.legvander(xx,1)@p
        if np.any(model[valid]<.2*np.median(y)):continue
        # Borrowed continua remain distinguishable and carry a conservative floor.
        cont[i,valid]=model[valid]
        scatter=max(1.4826*np.median(abs(y-A@p)),np.median(e),.02*np.median(y))
        ce[i,valid]=scatter
        flags[i,valid] &= np.uint16(65535-CONT_WEAK)
        flags[i,valid] |= CONT_TRANSFER
        extrap=valid & ((xx<a.min())|(xx>a.max()))
        flags[i,extrap] |= CONT_EXTRAP
        rec.update(status='overlap_transferred',transfer_bins=len(a),transfer_heldout_sigma=float(np.median(abs(res))))


def match_overlaps(data, grid):
    """Global regularized smooth log-response fit, validated on held-out blocks.

    Relative matching never supplies absolute continuum information. Corrections
    are capped at 15%, only within each order's observed constraint support;
    outside it the correction is held constant. No line-scale spline is fitted.
    """
    f,v=data['flux'],data['var'];n=len(f)
    constraints=[]; supports=[[] for _ in range(n)]
    centers=np.zeros(n); spans=np.ones(n)
    for i in range(n):
        g=np.isfinite(f[i])
        if g.any():
            centers[i]=(grid[g].min()+grid[g].max())/2
            spans[i]=max(np.ptp(grid[g])/2,1e-6)
    for i in range(n):
        for j in range(i+1,n):
            good=np.isfinite(f[i]+f[j]+v[i]+v[j]) & (f[i]>.15)&(f[j]>.15)
            good &= continuum_mask(grid) & (data['coverage'][i]>.95)&(data['coverage'][j]>.95)
            ids=np.flatnonzero(good)
            if len(ids)<80:
                continue
            for block in np.unique(ids//32):
                ix=ids[ids//32==block]
                if len(ix)<12:
                    continue
                a,b=np.median(f[i,ix]),np.median(f[j,ix])
                # Use ratios of binned fluxes; avoid a per-pixel SNR selection.
                ea=1.2533*np.sqrt(np.median(v[i,ix])/len(ix));eb=1.2533*np.sqrt(np.median(v[j,ix])/len(ix))
                if a/ea<5 or b/eb<5:
                    continue
                y=np.log(a/b)
                scatter=1.4826*np.median(np.abs(np.log(f[i,ix]/f[j,ix])-y))
                error=max(np.hypot(ea/a,eb/b),scatter/np.sqrt(len(ix)),.003)
                wl=float(np.median(grid[ix]))
                constraints.append((i,j,wl,y,error,int(block%2)))
                supports[i].append(wl);supports[j].append(wl)
    report=dict(blocks=len(constraints),status='insufficient_overlap',accepted=False)
    factors=np.ones_like(f)
    if len(constraints)<8:
        return factors,report
    y=np.array([c[3] for c in constraints]);e=np.array([c[4] for c in constraints])
    train=np.array([c[5] for c in constraints])==0;test=~train
    if min(train.sum(),test.sum())<3:
        return factors,report
    before=float(np.median(np.abs(y[test])))
    def matrices(ncoef):
        A=np.zeros((len(y),ncoef*n))
        for q,(i,j,w,*_) in enumerate(constraints):
            A[q,ncoef*i:ncoef*(i+1)]=np.polynomial.legendre.legvander((w-centers[i])/spans[i],ncoef-1)[0]
            A[q,ncoef*j:ncoef*(j+1)]=-np.polynomial.legendre.legvander((w-centers[j])/spans[j],ncoef-1)[0]
        return A,np.tile([.05,.03,.02,.015][:ncoef],n)
    def solve(sel,A,prior):
        J=np.vstack([A[sel]/e[sel,None],np.diag(1/prior)])
        rhs=np.r_[y[sel]/e[sel],np.zeros(len(prior))]
        return least_squares(lambda p:J@p-rhs,np.zeros(len(prior)),jac=lambda p:J.copy(),
                             bounds=(-.12,.12),loss='soft_l1',max_nfev=100).x
    trials=[];best=None
    for ncoef in (2,3,4):
        A,prior=matrices(ncoef);p=solve(train,A,prior)
        # Validate the actual capped multiplicative correction, not an
        # unconstrained polynomial whose extrapolation would later be clipped.
        delta=[]
        for i,j,w,*_ in constraints:
            aa=np.polynomial.legendre.legval((w-centers[i])/spans[i],p[ncoef*i:ncoef*(i+1)])
            bb=np.polynomial.legendre.legval((w-centers[j])/spans[j],p[ncoef*j:ncoef*(j+1)])
            delta.append(np.clip(aa,-np.log(1.15),np.log(1.15))-np.clip(bb,-np.log(1.15),np.log(1.15)))
        score=float(np.median(abs(y[test]-np.asarray(delta)[test])))
        trials.append(dict(coefficients_per_order=ncoef,heldout_residual=score))
        if best is None or (score<.9*best[0] and best[0]-score>.0005):
            best=(score,ncoef,A,prior)
    after,ncoef,A,prior=best
    # A correction must help held-out data materially, not merely its training set.
    accepted=after < .95*before and before-after > .001
    report.update(status='validated' if accepted else 'no_heldout_improvement',
                  accepted=bool(accepted),heldout_before=before,heldout_after=after,
                  coefficients_per_order=ncoef,model_trials=trials)
    if accepted:
        p=solve(np.ones(len(y),bool),A,prior)
        for i in range(n):
            if not supports[i]:continue
            x=(np.clip(grid,min(supports[i]),max(supports[i]))-centers[i])/spans[i]
            response=np.polynomial.legendre.legval(x,p[ncoef*i:ncoef*(i+1)])
            factors[i]=np.exp(np.clip(response,-np.log(1.15),np.log(1.15)))
    residual=y-np.array([np.log(np.interp(w,grid,factors[i])/np.interp(w,grid,factors[j])) for i,j,w,*_ in constraints])
    report['residual_p90']=float(np.percentile(abs(residual),90))
    report['constraints']=[dict(order_a=i,order_b=j,wave=w,log_ratio=y,error=e,residual=float(r)) for (i,j,w,y,e,s),r in zip(constraints,residual)]
    return factors,report


def combine_resampled(data, factors=None):
    f,v=data['flux'],data['var']
    if factors is None:factors=np.ones_like(f)
    f=f/factors;v=v/factors**2
    good=np.isfinite(f)&np.isfinite(v)&(v>0)
    iv=np.divide(1,v,out=np.zeros_like(v),where=good)
    den=iv.sum(0);alpha=np.divide(iv,den,out=np.zeros_like(iv),where=den>0)
    flux=np.sum(np.where(good,f,0)*alpha,axis=0);flux[den==0]=np.nan
    var=np.divide(1,den,out=np.full_like(den,np.nan),where=den>0)
    total=csr_matrix((len(den),len(den)))
    for i,cov in enumerate(data['covariance']):
        coeff=alpha[i]/factors[i]
        total+=diags(coeff)@cov@diags(coeff)
    mask=np.bitwise_or.reduce(np.where(good,data['flags'],0),axis=0)
    mask[den==0] |= NO_DATA
    n=good.sum(0)
    scatter=np.sum(np.where(good,(f-flux)**2,0)*iv,axis=0)
    reduced=np.divide(scatter,n-1,out=np.full_like(den,np.nan),where=n>1)
    # Report disagreement; do not automatically reject one of just two orders.
    mask[(n>1)&(reduced>9)] |= OVERLAP_TENSION
    effective_wave=np.sum(alpha*data['centers'],axis=0)
    effective_wave[den==0]=data['grid'][den==0]
    return dict(flux=flux,err=np.sqrt(var),norder=n,mask=mask,covariance=total,wave=effective_wave,
                experimental=np.max(np.where(good,data['experimental'],0),axis=0),
                coverage=np.max(data['coverage'],axis=0),chi2=reduced,alpha=alpha)


def process_arrays(wave,flux,err,experimental=None,match=True,resampler='native_bins'):
    cont,ce,clean,flags,records=fit_continua(wave,flux,err)
    nf=clean/cont;ne=err/cont
    grid,step=make_grid(wave)
    transfer_continua(wave,clean,err,cont,ce,flags,records,grid,step)
    nf=clean/cont;ne=err/cont
    data=resample_orders(wave,nf,ne,grid,step,flags,experimental,method=resampler)
    factors,report=match_overlaps(data,grid) if match else (np.ones_like(data['flux']),dict(status='disabled',accepted=False))
    merged=combine_resampled(data,factors)
    # Continuum fit errors are correlated within each order, not independent per
    # pixel; store their envelope separately, never claim they are photon noise.
    relative=np.zeros_like(data['flux'])
    for i,op in enumerate(data['operators']):
        relative[i]=op@np.nan_to_num(ce[i]/cont[i],nan=0)
    merged['cont_relerr']=np.sum(merged['alpha']*relative,axis=0)
    merged.update(grid=grid,step=step,order_wave=wave,continuum=cont,continuum_error=ce,resampler=resampler,
                  clean_flux=clean,normalized_flux=nf,normalized_err=ne,
                  order_flags=flags,order_records=records,overlap_report=report,
                  factors=factors,resampled=data)
    return merged


def save_product(path,result,header=None,source=None):
    path=Path(path)
    primary=fits.PrimaryHDU(header=header.copy() if header is not None else None)
    primary.header['PRODUCT']='HIRES MAKEE final 1D spectrum'
    if 'NPIX' in primary.header:primary.header['ORIGNPIX']=primary.header['NPIX']
    primary.header['NPIX']=len(result['wave'])
    primary.header['MERGEALG']='UVES_IVAR_JOINT'
    primary.header['MRGVER']=VERSION
    primary.header['SAMPLER']=result['resampler']
    primary.header['MRGSHA']=SOURCE_SHA256
    primary.header['DVPIX']=result['step']*299792.458
    primary.header['COVNOTE']='New rebin covariance only; inherited covariance unknown'
    primary.header['WAVENOTE']='WAVE is weighted native center for native_bins; GRID nominal'
    primary.header['CNORM']='Protected robust continuum; inspect MASK and QA'
    primary.header['CONTERR']='Fit envelope only; absolute continuum systematic unknown'
    primary.header['MRGSCALE']=bool(result['overlap_report'].get('accepted',False))
    for bit,name in ((NO_DATA,'NO_DATA'),(CONT_EXTRAP,'CONT_EXTRAP'),(CONT_WEAK,'CONT_WEAK'),(OVERLAP_TENSION,'OVERLAP_TENSION'),(CONT_TRANSFER,'CONT_TRANSFER')):
        primary.header[f'MSK{bit}']=name
    if source:
        primary.header['SRCFILE']=str(Path(source).name)
        primary.header['SRCSHA']=hashlib.sha256(Path(source).read_bytes()).hexdigest()
    columns=[]
    for name,key,fmt in [('WAVE','wave','D'),('GRID','grid','D'),('FLUX','flux','D'),('ERR','err','D'),('NORDER','norder','I'),('MASK','mask','I'),('EXPERIMENTAL','experimental','B'),('COVERAGE','coverage','D'),('OVERLAP_CHI2','chi2','D'),('CONT_RELERR','cont_relerr','D')]:
        columns.append(fits.Column(name=name,format=fmt,array=result[key]))
    # Store all nonzero upper diagonals as sparse covariance: no fixed-band loss.
    cov=result['covariance'].tocoo();g=(cov.col>cov.row)&(cov.data!=0)
    covariance=fits.BinTableHDU.from_columns([
        fits.Column(name='ROW',format='J',array=cov.row[g]),
        fits.Column(name='COL',format='J',array=cov.col[g]),
        fits.Column(name='COV',format='D',array=cov.data[g])],name='REBIN_COV')
    # Native order products make every normalization recoverable and auditable.
    hdus=[primary,fits.BinTableHDU.from_columns(columns,name='SPECTRUM'),covariance]
    for name,key in [('ORDER_WAVE','order_wave'),('CONTINUUM','continuum'),('CONT_ERR','continuum_error'),('ORDER_NORM','normalized_flux'),('ORDER_ERR','normalized_err'),('ORDER_MASK','order_flags')]:
        hdus.append(fits.ImageHDU(data=result[key],name=name))
    native_scale=np.array([np.interp(w,result['grid'],s) for w,s in zip(result['order_wave'],result['factors'])])
    hdus.append(fits.ImageHDU(data=native_scale,name='ORDER_SCALE'))
    primary.header['SCLNOTE']='CONTINUUM and ORDER_NORM precede ORDER_SCALE correction'
    tmp=path.with_suffix('.fits.tmp')
    fits.HDUList(hdus).writeto(tmp,overwrite=True,checksum=True)
    tmp.replace(path)
    path.with_suffix('.merge.json').write_text(json.dumps(dict(version=VERSION,orders=result['order_records'],overlap=result['overlap_report']),indent=2))


def plot_diagnostics(result,path,title=''):
    """Every native order, with protected anchors/weak regions clearly labelled."""
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    with PdfPages(path) as pdf:
        for i,w in enumerate(result['order_wave']):
            good=np.isfinite(w)&np.isfinite(result['clean_flux'][i])
            if good.sum()<8:continue
            scale=np.interp(w,result['grid'],result['factors'][i])
            c=result['continuum'][i]*scale
            fig,axes=plt.subplots(3,1,figsize=(11,7),sharex=True)
            axes[0].plot(w[good],result['clean_flux'][i,good],lw=.5,label='Coadded flux')
            axes[0].plot(w[good],c[good],lw=1,label='Continuum with relative correction')
            limit=np.percentile(result['clean_flux'][i,good],[1,99]);span=max(np.ptp(limit),1e-12)
            axes[0].set_ylim(limit[0]-.15*span,limit[1]+.2*span)
            axes[0].set_ylabel('Flux');axes[0].legend(fontsize=8)
            axes[1].plot(w[good],result['normalized_flux'][i,good]/scale[good],lw=.5,label='Normalized order')
            select=(result['wave']>=w[good].min())&(result['wave']<=w[good].max())
            axes[1].plot(result['wave'][select],result['flux'][select],lw=.7,alpha=.65,label='Merged spectrum')
            axes[1].axhline(1,color='black',ls='--',lw=.5);axes[1].set(ylabel='Normalized flux',ylim=(-.1,1.6));axes[1].legend(fontsize=8)
            axes[2].plot(result['wave'][select],result['norder'][select],lw=.7,label='Contributing orders')
            weak=(result['order_flags'][i]&CONT_WEAK)>0
            extrap=(result['order_flags'][i]&CONT_EXTRAP)>0
            axes[2].fill_between(w[good],0,1,where=weak[good],alpha=.25,color='red',label='Provisional continuum')
            axes[2].fill_between(w[good],0,.5,where=extrap[good],alpha=.25,color='orange',label='Extrapolated continuum')
            axes[2].set(xlabel='Wavelength (Å; input frame preserved)',ylabel='Contributions');axes[2].legend(fontsize=8)
            for ax in axes:ax.grid(alpha=.15)
            fig.suptitle(f'{title} — Order {i} — {result["order_records"][i]["status"]}')
            fig.tight_layout();pdf.savefig(fig);plt.close(fig)


def process_directory(input_dir,output_dir,plots=True,resampler='native_bins'):
    input_dir,output_dir=Path(input_dir),Path(output_dir)
    output_dir.mkdir(parents=True,exist_ok=True)
    records=[]
    for source in sorted(input_dir.glob('*coadd_ccd*.fits')):
        with fits.open(source) as h:
            header=h[0].header.copy()
            w,f,e=(h[k].data.astype(float) for k in ('WAVE','FLUX','ERR'))
            exp=h['EXPERIMENTAL'].data.copy() if 'EXPERIMENTAL' in h else None
        # Protection windows are defined at rest; never silently transform RVs.
        if not header.get('RESTFRM',False):
            raise ValueError(f'{source}: overlap continuum requires RESTFRM=True')
        r=process_arrays(w,f,e,exp,resampler=resampler)
        name=source.name.replace('coadd_','final_')
        if name==source.name:name=source.stem+'_final.fits'
        dest=output_dir/name
        save_product(dest,r,header,source)
        if plots:plot_diagnostics(r,output_dir/(source.stem+'_diagnostic.pdf'),source.stem)
        records.append(dict(source=str(source),sha256=hashlib.sha256(source.read_bytes()).hexdigest(),output=str(dest),
                            orders=len(w),overlap_pixels=int((r['norder']>1).sum()),
                            weak_continuum_pixels=int(((r['mask']&CONT_WEAK)>0).sum())))
        print(f'Saved {dest}',flush=True)
    provenance=dict(method='overlap',resampler=resampler,version=VERSION,source=str(Path(__file__).resolve()),
                    sha256=SOURCE_SHA256,edge_trim=0,
                    protected_regions=PROTECTED,inputs=records,
                    covariance='New merge only; inherited coadd covariance unknown',
                    continuum='Fit envelope only; systematic stellar continuum error unknown')
    (output_dir/'postprocess_provenance.json').write_text(json.dumps(provenance,indent=2))
    return provenance
