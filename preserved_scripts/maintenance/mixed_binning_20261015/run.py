"""Reproduce historical pair averaging on current extractions, once per arm.

Never infer sampling from the setup directory: some blue inputs are already
rebinned. Source trees and previous adopted products are read-only.
"""
from pathlib import Path
import sys, json, hashlib, shutil
import numpy as np
from numpy.polynomial import Polynomial
from astropy.io import fits

SHARED = Path('/home/aguado/Desktop/HIRES_keck_shared')
sys.path.insert(0, str(SHARED))
import hires_handle_base as h
import hires_postprocess as pp
ROOT = Path('/home/aguado/Desktop/HIRES_definitivo/objects/DESI')

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def prepare(obj):
    root = ROOT / obj
    branch = root / 'combined_b2x2_current'
    branch.mkdir(exist_ok=True)
    configs = [json.loads(p.read_text()) for p in sorted(root.glob('setup*/config.json'))]
    cfg = dict(configs[0])
    cfg.update(base_path=str(branch/'reduction/pipeline_inputs'), output_dir=str(branch/'processed'),
               target_label=obj, reference_exposure={'10350':'HI.20260623.25560.65','47925':'HI.20260706.23833.24'}[obj],
               coadd_rejection_mode='error_aware', coadd_sigma_clip=5.0, coadd_bad_order_fraction=0.2,
               coadd_union_orders=True, coadd_scale_to_reference=True, coadd_min_valid_fraction=0.2)
    cfg['allowed_base_exposures'] = sorted({e for c in configs for e in c['allowed_base_exposures']})
    for key in ['trace_plot_sources','native_rv_regions_by_exposure']:
        cfg[key] = {e:v for c in configs for e,v in c.get(key,{}).items()}
    cfg['rv_strategy_note'] = ('Mixed-binning current reduction: pair-average only native spectral sampling; '
        'already rebinned arms copied unchanged. Pixel CCF enabled, followed by two-template per-CCD RV selection '
        'and correction. G-band / Mg / Halpha; explicit failed-arm fallbacks recorded below. '
        'Error-aware 5-sigma coaddition and supported-region bad-order rejection; union of orders. '
        'Frozen-continuum inverse-variance tapered overlap merge in postprocessing. '
        'Software binning reproduces sampling, not the read-noise advantage of on-chip binning.')
    records=[]
    seen=set()
    for c in configs:
        for ccd in c['ccds']:
            indir=Path(c['base_path'])/'makee'/ccd/'fits'
            for exp in c['allowed_base_exposures']:
                paths={}
                for kind in ['Flux','Err','Flat']:
                    matches=list(indir.glob(f'{exp}_*_{kind}.fits*'))
                    if len(matches)!=1: raise RuntimeError((obj,exp,ccd,kind,matches))
                    paths[kind]=matches[0]
                assert (exp,ccd) not in seen
                seen.add((exp,ccd))
                arrays={k:np.asarray(fits.getdata(p),float) for k,p in paths.items()}
                header=fits.getheader(paths['Flux'])
                n=arrays['Flux'].shape[1]
                assert all(a.shape==arrays['Flux'].shape for a in arrays.values())
                if n in (4056,4096): factor=2
                elif n in (2028,2048): factor=1
                else: raise ValueError((exp,ccd,n))
                b=str(header.get('BINNING','')).replace(' ','')
                assert (factor==2 and b in ('1,2','2,1')) or (factor==1 and b=='2,2'), (exp,ccd,n,b)
                before=h.reconstruct_wavelength_makee(header,arrays['Flux'])
                invalid=~(np.isfinite(arrays['Flux'])&np.isfinite(arrays['Flat'])&np.isfinite(arrays['Err'])&(arrays['Err']>0))
                if factor==2:
                    bad=invalid.reshape(len(invalid),n//2,2).any(axis=2)
                    for k,a in arrays.items():
                        pairs=a.reshape(len(a),n//2,2)
                        arrays[k]=np.sqrt((pairs*pairs).sum(axis=2))/2 if k=='Err' else pairs.mean(axis=2)
                        arrays[k][bad]=np.nan
                outdir=Path(cfg['base_path'])/'makee'/ccd/'fits'
                outdir.mkdir(parents=True,exist_ok=True)
                for k,p in paths.items():
                    dst=outdir/p.name.replace('.gz','')
                    hd=fits.getheader(p)
                    if factor==2:
                        for order in range(1,arrays[k].shape[0]+1):
                            k0,k4=f'WV_0_{order:02d}',f'WV_4_{order:02d}'
                            co=np.array([float(x) for x in (header[k0]+' '+header[k4]).split()])
                            new=Polynomial(co)(Polynomial([.5,2])).coef
                            new=np.pad(new,(0,8-len(new)))
                            hd[k0]=' '.join(f'{v:.15E}' for v in new[:4])
                            hd[k4]=' '.join(f'{v:.15E}' for v in new[4:])
                        hd['BINNING']='2, 2'; hd['CCDSUM']='2 2'; hd['SOFTBIN']=2
                        hd.add_history('Pair average in dispersion; Err=sqrt(err0^2+err1^2)/2; invalid pairs masked.')
                        fits.PrimaryHDU(arrays[k].astype('float32'),hd).writeto(dst,overwrite=True,checksum=True)
                    else:
                        # All current inputs are uncompressed; preserve all HDUs.
                        with fits.open(p) as hdul: hdul.writeto(dst,overwrite=True,checksum=True)
                newhead=fits.getheader(outdir/paths['Flux'].name.replace('.gz',''))
                after=h.reconstruct_wavelength_makee(newhead,arrays['Flux'])
                expected=before if factor==1 else before.reshape(len(before),n//2,2).mean(axis=2)
                delta=float(np.nanmax(abs(after-expected)))
                assert delta<1e-4, (exp,ccd,delta)
                records.append(dict(exposure=exp,ccd=ccd,factor=factor,shape=list(arrays['Flux'].shape),
                                    wavelength_centroid_max_error_A=delta,
                                    sources={k:{'path':str(p),'sha256':sha(p)} for k,p in paths.items()}))
    (branch/'input_manifest.json').write_text(json.dumps(records,indent=2))
    (branch/'config.json').write_text(json.dumps(cfg,indent=2))
    return branch,cfg

if __name__=='__main__':
    obj=sys.argv[1]
    branch,cfg=prepare(obj)
    print('PREPARED',obj,len(cfg['allowed_base_exposures']),flush=True)
    h.main(cfg)
    pp.main(input_dir=branch/'processed',output_dir=branch/'processed',method='frozen_overlap')
    print('COMPLETE',obj,flush=True)
