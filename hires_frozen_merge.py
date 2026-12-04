"""Legacy continuum + covariance-aware common-grid merge, with tapered order ends.

No response matching. Does not alter extraction, RV, exposure coaddition or trim.
Weights taper over eight output pixels to avoid abruptly switching partially
covered boundary pixels. The propagated variance uses those actual weights.
"""
from pathlib import Path
import hashlib,json
import numpy as np
from scipy.ndimage import distance_transform_edt
from scipy.sparse import diags
from astropy.io import fits
import hires_order_merge as m
VERSION='frozen_overlap_20261014_v1'
TAPER_PIXELS=8

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def normalize(source):
 import hires_postprocess as pp
 header,w,f,e,_=pp.load_coadd_ccd(source)
 w,f,e=pp.trim_orders(w,f,e,edge_trim=pp.EDGE_TRIM)
 c=pp.estimate_continuum_iterative(w,f,poly_degree=pp.CONT_POLY_DEGREE,n_iter=5,lowrej=1.,highrej=2.,broad_size=60,broad_threshold_high=1.02,broad_threshold_low=.98,broad_dilate=100,min_broad_width=15)
 nf,ne=pp.normalize_with_continuum(f,e,c);keep=pp.filter_orders_by_sn(nf,ne,sn_threshold=pp.MIN_SN_ORDER)
 ha=(w>=6550)&(w<=6580)&np.isfinite(nf+ne)&(ne>0)
 for i in range(len(keep)):
  if ha[i].sum()>=30 and np.median(nf[i,ha[i]]/ne[i,ha[i]])>=pp.MIN_SN_ORDER:keep[i]=True
 if not keep.any():raise ValueError('No accepted normalized orders')
 flags=np.zeros(w.shape,np.uint16);experimental=np.zeros(w.shape,np.uint8)
 with fits.open(source) as h:
  if 'MASK' in h:flags=h['MASK'].data.astype(np.uint16)
  if 'EXPERIMENTAL' in h:experimental=h['EXPERIMENTAL'].data.astype(np.uint8)
 return dict(header=header,wave=w[keep],flux=nf[keep],err=ne[keep],continuum=c[keep],raw_flux=f[keep],keep=keep,flags=flags[keep],experimental=experimental[keep])

def combine(data):
 r=m.combine_resampled(data)
 taper=np.array([np.sin(.5*np.pi*np.minimum(distance_transform_edt(np.pad(g>1e-8,1))[1:-1]/TAPER_PIXELS,1))**2 for g in data['coverage']])
 good=np.isfinite(data['var'])&(data['var']>0)&np.isfinite(data['flux'])
 iv=np.divide(1,data['var'],out=np.zeros_like(data['var']),where=good)*taper*data['coverage']**2
 den=iv.sum(0);alpha=np.divide(iv,den,out=np.zeros_like(iv),where=den>0)
 r['alpha']=alpha;r['flux']=np.sum(np.where(good,data['flux'],0)*alpha,axis=0);r['flux'][den==0]=np.nan
 r['covariance']=sum((diags(alpha[i])@cv@diags(alpha[i]) for i,cv in enumerate(data['covariance'])))
 r['err']=np.sqrt(r['covariance'].diagonal());r['err'][den==0]=np.nan
 r['wave']=data['grid'].copy()
 # chi2 remains the unmodified inverse-variance consistency diagnostic, not
 # reduced by the taper. It must still flag disagreement between real orders.
 return r

def merge(native):
 grid,step=m.make_grid(native['wave'])
 data=m.resample_orders(native['wave'],native['flux'],native['err'],grid,step,native['flags'],native['experimental'],method='footprint')
 r=combine(data);r.update(grid=grid,step=step)
 return r,data

def write(path,source,native,r):
 import hires_postprocess as pp
 header=native['header'].copy();header['PRODUCT']='HIRES normalized merged spectrum';header['MERGEALG']='FROZEN_IVAR_TAPER';header['MRGVER']=VERSION;header['MRGSHA']=sha(__file__);header['SRCFILE']=Path(source).name;header['SRCSHA']=sha(source);header['NPIX']=len(r['wave']);header['SAMPLER']='footprint';header['TAPERPX']=TAPER_PIXELS;header['CNORM']='Legacy polynomial; no overlap response adjustment';header['EDGETRIM']=pp.EDGE_TRIM;header['MINORDER']=pp.MIN_SN_ORDER;header['CONTDEG']=pp.CONT_POLY_DEGREE;header['COVNOTE']='New rebin covariance; inherited and continuum covariance unknown';header['HAPRESRV']=True;header['TESTONLY']=False;header['CHI2NOTE']='Untapered inverse-variance overlap consistency statistic'
 cols=[fits.Column(name=k,format=fmt,array=r[v]) for k,v,fmt in [('WAVE','wave','D'),('GRID','grid','D'),('FLUX','flux','D'),('ERR','err','D'),('NORDER','norder','I'),('MASK','mask','I'),('EXPERIMENTAL','experimental','B'),('COVERAGE','coverage','D'),('OVERLAP_CHI2','chi2','D')]]
 cv=r['covariance'].tocoo();g=(cv.col>cv.row)&(cv.data!=0)
 hdus=[fits.PrimaryHDU(header=header),fits.BinTableHDU.from_columns(cols,name='SPECTRUM'),fits.BinTableHDU.from_columns([fits.Column(name=k,format=fmt,array=v[g]) for k,fmt,v in [('ROW','J',cv.row),('COL','J',cv.col),('COV','D',cv.data)]],name='REBIN_COV')]
 for k,v in [('ORDER_WAVE',native['wave']),('ORDER_NORM',native['flux']),('ORDER_ERR',native['err']),('CONTINUUM',native['continuum']),('KEEP_ORDER',native['keep'].astype(np.uint8))]:hdus.append(fits.ImageHDU(v,name=k))
 path=Path(path);tmp=path.with_suffix('.fits.tmp');fits.HDUList(hdus).writeto(tmp,overwrite=True,checksum=True);tmp.replace(path)

def render(directory):
 import matplotlib;matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 directory=Path(directory);files=sorted(directory.glob('*final_ccd*.fits'))
 groups={}
 for p in files:groups.setdefault(p.name.split('final_ccd')[0],[]).append(p)
 for prefix,paths in groups.items():
  obj=prefix.rstrip('_');fig,axs=plt.subplots(len(paths),1,figsize=(16,3.3*len(paths)),squeeze=False)
  arrays=[]
  for ax,p in zip(axs[:,0],paths):
   a=fits.getdata(p,1);arrays.append(a);ax.plot(a['WAVE'],a['FLUX'],lw=.45);ax.axhline(1,color='gray',lw=.5);ax.set(title=p.stem.rsplit('_',1)[-1].upper()+(' — overlap merge' if fits.getheader(p).get('MERGEALG')=='FROZEN_IVAR_TAPER' else ' — previous final retained (QA)'),ylabel='Normalized flux',xlabel='Rest air wavelength (Å)',ylim=(-.05,1.4))
  fig.suptitle(obj+' — normalized overlap merge');fig.tight_layout();fig.savefig(directory/(obj+'_merged_overview.png'),dpi=140);plt.close(fig)
  render_features(directory, prefix=prefix)

def render_features(directory, prefix=None):
 """Restore the original 42-panel diagnostic, including local normalization.

Use current coadds, exactly as the original handle diagnostic did. This is a
visual local-continuum diagnostic; it never edits final spectra or their merge.
 """
 import hires_diagnostic_plots as diag
 directory=Path(directory)
 prefixes=[prefix] if prefix is not None else sorted({p.name.split('coadd_ccd')[0] for p in directory.glob('*coadd_ccd*.fits')})
 for pre in prefixes:
  coadd={}
  for ccd in ['ccd1','ccd2','ccd3']:
   path=directory/(pre+'coadd_'+ccd+'.fits')
   if path.exists():
    with fits.open(path) as h:
     coadd[ccd]={key:h[key.upper()].data.copy() for key in ['wave','flux','err']}
  if not coadd:
   # A staging directory can contain only merged final spectra. Keep the same
   # visual layout while representing its available data as a single segment.
   for ccd in ['ccd1','ccd2','ccd3']:
    path=directory/(pre+'final_'+ccd+'.fits')
    if path.exists():
     a=fits.getdata(path,1);coadd[ccd]={key:np.asarray(a[key.upper()])[None,:] for key in ['wave','flux','err']}
  if coadd:diag.plot_feature_grid_rest_from_coadd(coadd,{ccd:0. for ccd in coadd},directory/(pre.rstrip('_')+'_merged_features.png'))


def process_directory(input_dir,output_dir):
 import hires_postprocess as pp
 output_dir=Path(output_dir);output_dir.mkdir(parents=True,exist_ok=True)
 stage=output_dir/'.frozen_overlap_pending';stage.mkdir(exist_ok=True);rows=[];products=[]
 for source in sorted(Path(input_dir).glob('*coadd_ccd*.fits')):
  native=normalize(source);r,data=merge(native);checks=line_checks(native,data,r)
  out=stage/source.name.replace('coadd_','final_');write(out,source,native,r);products.append(out)
  pdf=stage/(source.stem+'_diagnostic.pdf')
  pp.plot_orders_diagnostic_pdf(native['wave'],native['raw_flux'],native['continuum'],native['flux'],pdf,title=source.name);products.append(pdf)
  rows.append(dict(source=str(source),sha256=sha(source),output=str(output_dir/out.name),max_line_area_bias=max((abs(t['area_bias']) for t in checks),default=0),line_checks=checks))
 provenance=dict(method='frozen_overlap',version=VERSION,source=__file__,sha256=sha(__file__),edge_trim=pp.EDGE_TRIM,min_sn_order=pp.MIN_SN_ORDER,continuum_degree=pp.CONT_POLY_DEGREE,taper_pixels=TAPER_PIXELS,products=rows)
 (stage/'postprocess_provenance.json').write_text(json.dumps(provenance,indent=2))
 if any(x['max_line_area_bias']>=.02 for x in rows):
  raise RuntimeError('Overlap line-transfer QA failed; current finals unchanged. Inspect '+str(stage))
 for product in products:product.replace(output_dir/product.name)
 (stage/'postprocess_provenance.json').replace(output_dir/'postprocess_provenance.json')
 render(output_dir)
 return rows


def restore_current_samples(native,old):
 """Recover archived legacy normalization by exact native wavelength identity.

Used only for migration of legacy products with custom continuum/trim settings.
No interpolation and no ambiguous duplicate wavelength assignment is allowed.
 """
 n={k:v.copy() if isinstance(v,np.ndarray) else v for k,v in native.items()}
 wave=n['wave'];valid=np.isfinite(wave+n['flux']+n['err'])&(n['err']>0)
 keys=np.round(wave[valid],6);oldkeys=np.round(old['WAVE'],6)
 if len(np.unique(oldkeys))!=len(oldkeys):raise ValueError('Duplicate archived final wavelengths')
 if len(np.unique(keys))!=len(keys):
  import hires_postprocess as pp
  w,f,e=pp.merge_orders(n['wave'],n['flux'],n['err'])
  if len(w)!=len(old) or not np.allclose(w,old['WAVE'],rtol=0,atol=1e-8):raise ValueError('Ambiguous native group mapping')
  # Keep relative native weights and contrasts within each duplicate group;
  # only allow a numerically tiny common correction to its archived aggregate.
  j=np.searchsorted(oldkeys,keys);counts=np.bincount(j,minlength=len(old))
  dup=counts>1
  if np.any(abs(f[dup]-old['FLUX'][dup])>np.maximum(1e-7,.001*abs(old['ERR'][dup]))) or not np.allclose(e[dup],old['ERR'][dup],rtol=.001,atol=1e-7):raise ValueError('Duplicate-group correction exceeds numerical tolerance')
  positions=np.flatnonzero(valid);original=n['flux'].ravel()[positions].copy();raw=original*n['continuum'].ravel()[positions]
  n['flux'].ravel()[positions]=original+(old['FLUX']-f)[j]
  n['err'].ravel()[positions]*=(old['ERR']/e)[j]
  nf=n['flux'].ravel()[positions];n['continuum'].ravel()[positions]=np.divide(raw,nf,out=np.full(len(nf),np.nan),where=nf!=0)
  n['header']['CNRESTOR']='Archived aggregates; duplicate relative weights preserved'
  return n

 idx=np.searchsorted(oldkeys,keys);inside=idx<len(oldkeys);idx=np.minimum(idx,len(oldkeys)-1);matched=inside&(oldkeys[idx]==keys)
 if matched.sum()!=len(old):raise ValueError('Current final contains samples absent from reconstructed native orders')
 positions=np.flatnonzero(valid);take=positions[matched];drop=positions[~matched]
 raw=(n['flux']*n['continuum']).ravel()[take]
 n['flux'].ravel()[take]=old['FLUX'][idx[matched]];n['err'].ravel()[take]=old['ERR'][idx[matched]]
 n['continuum'].ravel()[take]=np.divide(raw,old['FLUX'][idx[matched]],out=np.full(len(take),np.nan),where=old['FLUX'][idx[matched]]!=0)
 for k in ['wave','flux','err','continuum']:n[k].ravel()[drop]=np.nan
 n['header']['CNRESTOR']='Exact legacy final samples, by native wavelength identity'
 return n

def line_checks(n,data,r):
 grid=r['grid'];over=r['norder']>1;inds=np.flatnonzero(over)
 if not len(inds):return []
 # Quantiles plus both sides of every overlap interval, with two subpixel phases.
 bounds=np.flatnonzero(np.diff(np.r_[False,over,False]))
 centers=list(np.quantile(grid[inds],[.2,.5,.8]))+[grid[min(i,len(grid)-1)] for i in bounds]
 tests=[];dx=np.gradient(grid)
 for center0 in centers:
  for phase in [0.,.5]:
   center=center0+phase*np.interp(center0,grid,dx);sigma=max(.06,1.2*np.interp(center,grid,dx));g=abs(grid-center)<6*sigma
   if not g.any() or not np.all(r['norder'][g]>0):continue
   profile=.3*np.exp(-.5*((n['wave']-center)/sigma)**2)
   y=np.sum(np.array([op@np.nan_to_num(profile[i]) for i,op in enumerate(data['operators'])])*r['alpha'],axis=0)
   area=float(np.sum(y[g]*dx[g]));bias=area/(.3*sigma*np.sqrt(2*np.pi))-1
   tests.append(dict(center_A=float(center),sigma_A=float(sigma),phase=phase,area_bias=bias))
 return tests
