"""Native-pixel profile likelihood, generalized from the 9103 experiment.

No flux shift, observed-data resampling, or catalogue velocity replacement.
Templates are interpolated onto the original observed pixel wavelengths.
"""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from scipy.signal import find_peaks
C = 299792.458

def prepare(payload, regions, vacuum_to_air, edge_trim=20, min_pixels=80):
    parts=[]
    for w,f,e in zip(payload['wave'],payload['flux'],payload['err']):
        w=vacuum_to_air(w)
        for region in regions:
            good=np.isfinite(w)&np.isfinite(f)&np.isfinite(e)&(e>0)&(w>region[0])&(w<region[1])
            if edge_trim:good[:edge_trim]=False;good[-edge_trim:]=False
            if good.sum()<min_pixels:continue
            ww=w[good];ee=e[good];x=(ww-np.mean(region))/(.5*(region[1]-region[0]))
            B=np.column_stack([np.ones(len(x)),x,x*x])/ee[:,None]
            Q=np.linalg.qr(B,mode='reduced')[0];yw=f[good]/ee
            parts.append((ww,ee,Q,yw-Q@(Q.T@yw)))
    return parts

def fit(parts,tw,tf,velocity_range=(-1000.,1000.),step=2.,diagnostic=None):
    failure=dict(rv=None,error=None,error_scaled=None,accepted=False,flags=['no_pixels_or_template_coverage'],npix=0)
    if not parts:return failure
    good=np.isfinite(tw)&np.isfinite(tf);tw=np.asarray(tw)[good];tf=np.asarray(tf)[good]
    if len(tw)<4:return failure
    order=np.argsort(tw);tw=tw[order];tf=tf[order]
    lo,hi=velocity_range
    # Do not extrapolate a template or vary the observed pixel set with velocity.
    if any(w.min()/(1+hi/C)<tw.min() or w.max()/(1+lo/C)>tw.max() for w,_,_,_ in parts):return failure
    grid=np.arange(lo,hi+.5*step,step)
    n=sum(len(z[0])for z in parts);null=sum(z[3]@z[3]for z in parts)
    def chi(v):
        value=0.
        for w,e,Q,yr in parts:
            t=np.interp(w/(1+v/C),tw,tf)/e;t-=Q@(Q.T@t);tt=t@t;ty=t@yr
            value+=yr@yr-(max(0.,ty)**2/tt if tt>0 else 0.)
        return float(value)
    cc=np.array([chi(v) for v in grid]);j=int(np.argmin(cc))
    opt=minimize_scalar(chi,bounds=(max(lo,grid[j]-step),min(hi,grid[j]+step)),method='bounded',options={'xatol':1e-5})
    rv=float(opt.x);best=float(opt.fun);bounds=[]
    for direction in [-1,1]:
        endpoint=None;last=rv
        for x in (grid[grid<rv][::-1]if direction<0 else grid[grid>rv]):
            if chi(x)>=best+1:
                endpoint=float(brentq(lambda v:chi(v)-best-1,*sorted([last,x])));break
            last=x
        bounds.append(endpoint)
    er=(bounds[1]-bounds[0])/2 if all(x is not None for x in bounds) else None
    peaks,_=find_peaks(-cc);alt=[cc[k] for k in peaks if abs(grid[k]-rv)>20]
    delta=float(min(alt)-best)if alt else None;improvement=float(null-best);flags=[]
    if rv<lo+step or rv>hi-step:flags.append('search_boundary')
    if er is None:flags.append('open_interval')
    if improvement<25:flags.append('weak_template_signal')
    if delta is not None and delta<9:flags.append('ambiguous_minimum')
    red=best/max(n-4*len(parts)-1,1)
    result=dict(rv=rv,error=er,error_scaled=er*np.sqrt(max(1.,red))if er is not None else None,lower=bounds[0],upper=bounds[1],chi2=best,reduced_chi2=red,delta_chi2_null=improvement,delta_chi2_alternative=delta,npix=n,orders=len(parts),accepted=not flags,flags=flags)
    if diagnostic:np.savez_compressed(diagnostic,velocity=grid,chi2=cc)
    return result

def measure(spectra,ref_exp,config,base):
    regions=config['native_rv_regions'];anchor=config['native_rv_anchor_ccd']
    pname,pdir,pfiles=base.resolve_template_spec(config)
    sname,sdir,sfiles=base.resolve_template_spec(config,preset_key='rv_secondary_template_preset',dir_key='rv_secondary_template_dir')
    out=Path(config['output_dir']);diag=out/'native_rv_diagnostics';diag.mkdir(parents=True,exist_ok=True)
    detail=dict(reference_exposure=ref_exp,primary_name=pname+'_native',secondary_name=sname+'_native',loa_vrad=None,loa_sep_arcsec=None,regions=regions,exposure_order=sorted(spectra),exposures={},mode='rv_native_first')
    cache={};measurements={}
    def template(role,ccd):
        key=(role,ccd)
        if key not in cache:
            # Explicit ASCII templates permit the synthetic template used for 9103.
            override=config.get('native_rv_template_files',{}).get(role,{}).get(ccd)
            path=Path(override)if override else Path(pdir if role=='primary'else sdir)/(pfiles if role=='primary'else sfiles)[ccd]
            cache[key]=base.load_ascii_template(path)
        return cache[key]
    for exp,payload in spectra.items():
        exposure_regions=config.get('native_rv_regions_by_exposure',{}).get(exp,regions)
        measurements[exp]={};detail['exposures'][exp]={}
        for ccd in exposure_regions:
            if ccd not in payload:continue
            # Use the same supported pixels for both templates at every trial RV.
            primary_wave,_=template('primary',ccd);secondary_wave,_=template('secondary',ccd)
            vlo,vhi=config['native_rv_velocity_range']
            lower=max(np.nanmin(primary_wave),np.nanmin(secondary_wave))*(1+vhi/C)
            upper=min(np.nanmax(primary_wave),np.nanmax(secondary_wave))*(1+vlo/C)
            supported=[(max(a,lower+1e-5),min(b,upper-1e-5))for a,b in exposure_regions[ccd]if min(b,upper)>max(a,lower)]
            parts=prepare(payload[ccd],supported,base.vacuum_to_air,config['edge_trim'])
            vals={}
            for role in ['primary','secondary']:
                tw,tf=template(role,ccd)
                vals[role]=fit(parts,tw,tf,config['native_rv_velocity_range'],config['native_rv_grid_step'],diag/f'{exp}_{ccd}_{role}.npz')
            a,b=vals['primary'],vals['secondary'];flags=list(a['flags'])
            diagnostic_secondary=config.get('native_rv_secondary_diagnostic_only',False)
            if not diagnostic_secondary and config['native_rv_require_secondary']and not b['accepted']:flags.append('secondary_fit_flagged')
            if not diagnostic_secondary and a['rv'] is not None and b['accepted']:
                sig=np.hypot(a.get('error_scaled')or np.inf,b.get('error_scaled')or np.inf)
                if abs(a['rv']-b['rv'])>max(config['native_rv_template_tolerance'],3*sig):flags.append('template_disagreement')
            vals['regions_used']=supported
            vals['secondary_diagnostic_only']=diagnostic_secondary
            vals['flags']=flags;vals['use_for_coadd']=not flags;measurements[exp][ccd]=vals
        priorities=list(dict.fromkeys([anchor]+list(config.get('native_rv_fallback_ccds', ['ccd2','ccd3']))))
        accepted_anchor=next((c for c in priorities if measurements[exp].get(c,{}).get('use_for_coadd')),None)
        for ccd in payload:
            source=accepted_anchor or (anchor if anchor in measurements[exp] else ccd)
            v=measurements[exp].get(source);a=v['primary']if v else {};b=v['secondary']if v else {};accepted=v is not None and v['use_for_coadd']
            # Local measurements and adopted anchor RV have different meanings.
            local = measurements[exp].get(ccd)
            local_a = local['primary'] if local else {}
            local_b = local['secondary'] if local else {}
            detail['exposures'][exp][ccd]=dict(primary_rv=local_a.get('rv'),secondary_rv=local_b.get('rv'),primary_npix=local_a.get('npix',0),secondary_npix=local_b.get('npix',0),chosen_rv=a.get('rv')if accepted else None,chosen_source=('primary_native'if source==ccd else 'same_exposure_'+source)if accepted else 'excluded',decision='native_fit_then_rest_frame'if accepted else ';'.join(v['flags']if v else ['no_native_RV']),anchor_rv=a.get('rv')if accepted else None,measurement_status=('accepted' if local['use_for_coadd'] else 'flagged') if local else 'not_requested',measurement_flags=local['flags'] if local else [])
    (out/'native_rv_measurements.json').write_text(json.dumps(measurements,indent=2))
    return detail
