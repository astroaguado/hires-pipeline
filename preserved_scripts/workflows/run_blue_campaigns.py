"""Incremental blue recovery, preserving individual green/red extractions."""
from pathlib import Path
import sys,json,csv,re,os,shutil,concurrent.futures,argparse,traceback,time
import numpy as np
from astropy.io import fits
R=Path('/home/aguado/Desktop/HIRES_definitivo');P=R/'.support/campaigns';SH=R.parent/'HIRES_keck_shared';REC=R.parent/'desi/HIRES_recovery_20261005'
sys.path[:0]=[str(REC),str(SH/'hires_makee_recovery'),str(SH)]
import reduce_campaigns as red,edge_extract,staging,hires_handle_base as base,recover_existing
import trace_completion
red.R=P

def get_rows():
 inv=P/'raw_inventory.json'
 if inv.exists():return json.loads(inv.read_text())
 return [dict(file=x['file'],id=x['KOAID'].removesuffix('.fits'),night=x['DATE-OBS'],target=x['TARGNAME'],obstype=x['OBSTYPE'],binning=x['BINNING'].replace(' ',''),decker=x['DECKNAME'],ech=x['ECHANGL'],xd=x['XDANGL'],filter1=x['FIL1NAME'],filter2=x['FIL2NAME'],exptime=x['EXPTIME'],ra=x['RA'],dec=x['DEC'])for x in json.load(open(R/'inventory.json'))if x['DATE-OBS']=='2024-11-02']

def master(paths,out):
 if out.exists():return
 out.parent.mkdir(parents=True,exist_ok=True)
 with fits.open(paths[0])as hd:m=fits.HDUList([h.copy()for h in hd])
 for c in [1,2,3]:m[c].data=np.rint(np.median(np.array([fits.getdata(p,c)for p in paths],dtype=np.float32),axis=0)).astype('uint16')
 m[0].header['NCOMBINE']=len(paths);m[0].header.add_history('Median of selected compatible raw frames; setup membership retained.');m.writeto(out)
 out.with_suffix('.members.json').write_text(json.dumps(paths,indent=2))

def plan(rows,nights):
 groups=[];excluded=[]
 for s in rows:
  if s['night']not in nights or s['obstype']!='Object':continue
  if s['target'].lower()in ['venus','standard1','g64-12']or s['exptime']<300:
   excluded.append(dict(s,reason='standard, acquisition/short, or excluded target'));continue
  if s['binning']not in ['2,2','2,1']:
   excluded.append(dict(s,reason='native spatial binning not yet supported'));continue
  if 'gg475'in s['filter1'].lower():
   excluded.append(dict(s,reason='GG475 blocks UV'));continue
  group=next((g for g in groups if g['night']==s['night']and g['binning']==s['binning']and g['decker']==s['decker']and g['filter1']==s['filter1']and abs(g['ech']-s['ech'])<.002 and abs(g['xd']-s['xd'])<.005),None)
  if group is None:
   group={k:s[k]for k in ['night','binning','decker','filter1','filter2','ech','xd']};group['science']=[];groups.append(group)
  group['science'].append(s)
 for g in groups:
  g['setup']=f"{g['night']}__b{g['binning'].replace(',','x')}__e{g['ech']:.3f}__x{g['xd']:.3f}";g['calibrations']={};g['missing']=[]
  if g['decker']!='C5':g['setup']+='__d'+g['decker']
  for typ,name in [('Bias','bias'),('IntFlat','flat'),('Line','arc')]:
   candidates=[x for x in rows if x['night']==g['night']and x['obstype']==typ and x['binning']==g['binning']]
   if typ!='Bias':candidates=[x for x in candidates if x['decker']==g['decker']and x['filter1']==g['filter1']and abs(x['ech']-g['ech'])<.003 and abs(x['xd']-g['xd'])<.006]
   if not candidates:g['missing'].append(name);continue
   if typ!='Bias':
    dist=min(abs(x['xd']-g['xd'])for x in candidates);candidates=[x for x in candidates if abs(x['xd']-g['xd'])<dist+.0002]
   if typ=='IntFlat':
    med=float(np.median([x['exptime']for x in candidates]));candidates=[x for x in candidates if abs(x['exptime']-med)<=max(.15*med,.1)]
   g['calibrations'][name]=candidates
 return groups,excluded

def prepare(g):
 for name,cal in g['calibrations'].items():master([x['file']for x in cal],P/'masters'/g['setup']/f'master_{name}_raw.fits')
 # Trace references only: wavelength always from the matching setup's own arc.
 donor=None
 if False: # Prefer the science night's own traces; external donor is a validated fallback only.
  donor=json.load(open(REC/'donors.json'))['2025-05-02']
 if donor is None:
  bytarget={}
  for s in g['science']:bytarget.setdefault(s['target'],[]).append(s)
  seq=max(bytarget.values(),key=lambda a:sum(s['exptime']for s in a));d=P/'masters'/g['setup']/'trace_science_median.fits';master([s['file']for s in seq],d);donor=str(d)
 todo=[]
 for x in g['science']:todo.append(dict(exposure=x['id'],target=x['target'],night=g['setup'],obsdate=x['night'],setup=g['setup'],file=x['file'],donor=donor,binning=x['binning']))
 return todo

def old_index():
 index={}
 for name in ['flux','alt_flux']:
  for x in json.load(open(R.parent/'desi/HIRES_coverage_audit_20261005'/f'{name}.json')):
   exp=x.get('id','').removesuffix('.fits');p=Path(x['path']);m=re.search(r'_([123])_Flux',p.name)
   if exp and m and p.exists():index.setdefault((exp,int(m[1])),[]).append(p)
 # Add the newer individual Halpha recoveries not present in the initial audit.
 for folder in [REC/'targets',REC/'halpha_raw_only/targets']:
  for p in folder.glob('*/pipeline_inputs/makee/ccd*/fits/*Flux.fits'):
   exp,c=p.name.split('_Flux')[0].rsplit('_',1);index.setdefault((exp,int(c)),[]).insert(0,p)
 return index

def related(p,kind):
 q=Path(str(p).replace('_Flux','_'+kind))
 if q.exists():return q
 alt=Path(str(q)[:-3])if str(q).endswith('.gz')else Path(str(q)+'.gz')
 return alt if alt.exists()else q

def choose_old(s,c,index):
 good=[];nx=2048 if s['binning']=='2,2'else 4096
 for p in index.get((s['exposure'],c),[]):
  try:
   f,h=fits.getdata(p,header=True)
   if abs(f.shape[1]-nx)>(30 if nx==2048 else 50):continue
   e=fits.getdata(related(p,'Err'));flat=related(p,'Flat')
   if not flat.exists():continue
   w=base.reconstruct_wavelength_makee(h,f);valid=np.isfinite(f)&np.isfinite(w)&(e>0)
   if not np.all(np.diff(w,axis=1)>0):continue
   rank=(int((valid&(w>6550)&(w<6580)).sum()),int(valid.sum()))
   good.append((rank,p))
  except Exception:continue
 return max(good,key=lambda x:x[0])[1]if good else None

def worker(s,index):
 exp=s['exposure'];w=P/'makee_work'/exp/'blue_full';w.mkdir(parents=True,exist_ok=True)
 # Reuse decompressed trace frames to keep work directories compact.
 for name,src in [('obj',s['file']),('star',s['donor'])]:
  dest=w/f'{name}.fits'
  if not dest.exists():
   src=Path(src)
   if src.suffix=='.gz':
    cache=P/'raw_uncompressed'/src.name.removesuffix('.gz');cache.parent.mkdir(exist_ok=True)
    # Star is prepared serially by main before workers start.
    if not cache.exists():red.qa.copy_raw(src,cache)
    dest.symlink_to(cache.resolve())
   else:dest.symlink_to(src.resolve())
 q=red.run(s,'blue')
 if not q.get('valid'):
  # An incompatible/weak median trace can fail even when the object traces work.
  archive=w.with_name('blue_failed_'+str(time.time_ns()));w.rename(archive);w.mkdir()
  for name in ['obj','bias','flat','arc']:
   if (archive/(name+'.fits')).exists():(w/(name+'.fits')).symlink_to((archive/(name+'.fits')).resolve())
  (w/'star.fits').symlink_to((w/'obj.fits').resolve())
  q=red.run(dict(s,donor=s['file']),'blue')
 if q.get('valid'):
  selected,cq=trace_completion.complete(w,red.qa.quality)
  if cq.get('valid') and cq.get('shape',[0])[0]>q.get('shape',[0])[0]:
   print('TRACE COMPLETION',exp,q['shape'],cq['shape'],flush=True);w=selected;q=cq
 dst=R/'.support/targets'/re.sub(r'[^A-Za-z0-9_+-]','_',s['target'])/s['setup'];inp=dst/'pipeline_inputs/makee';records=[]
 for c,arm in enumerate(['blue','green','red'],1):
  if c==1:
   if not q.get('valid'):
    records.append(dict(ccd=1,status='unavailable',reason='MAKEE failed with median and own-object trace',quality=q));continue
   a={};h={}
   for kind in ['Flux','Err','Flat']:a[kind],h[kind]=fits.getdata(next(w.glob(kind+'-*.fits')),header=True)
   prior=P/'forced_edges'/exp/'model.json'
   if prior.exists()and json.loads(prior.read_text()).get('source_blue_work')!=str(w.resolve()):
    old=P/'previous_forced_edges'/exp;old.mkdir(parents=True,exist_ok=True)
    n=len(list(old.iterdir()));shutil.move(prior.parent,old/str(n))
   model=edge_extract.run(dict(s,blue_work=str(w)),P)
   if model:a,h=staging.extras(a,h,P/'forced_edges'/exp/'blue_counts_lambda.fits',w)
   out=inp/'ccd1/fits';out.mkdir(parents=True,exist_ok=True)
   for kind in a:fits.PrimaryHDU(a[kind].astype('float32'),header=h[kind]).writeto(out/f'{exp}_1_{kind}.fits',overwrite=True)
   records.append(dict(ccd=1,source=str(w),orders=len(a['Flux']),method='MAKEE + experimental blue apertures'))
  else:
   if c==3 and s['obsdate']>='2026-09-18':
    records.append(dict(ccd=c,status='unavailable',reason='known red CCD failure in this campaign'));continue
   src=choose_old(s,c,index)
   if src is None:
    aq=red.run(s,arm)
    if not aq.get('valid'):records.append(dict(ccd=c,status='unavailable'));continue
    src=Path(aq['flux']);paths={k:next(src.parent.glob(k+'-*.fits'))for k in ['Flux','Err','Flat']}
   else:paths={k:related(src,k)for k in ['Flux','Err','Flat']}
   out=inp/f'ccd{c}/fits';out.mkdir(parents=True,exist_ok=True)
   for kind,p in paths.items():
    dest=out/f'{exp}_{c}_{kind}.fits';a,h=fits.getdata(p,header=True);fits.PrimaryHDU(a,header=h).writeto(dest,overwrite=True)
   records.append(dict(ccd=c,source=str(src),method='existing individual retained'))
 result=dict(exposure=exp,target=s['target'],setup=s['setup'],experiment=str(dst),status='staged',arms=records)
 (w.parent/'staging.json').write_text(json.dumps(result,indent=2));return result

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--nights',nargs='+',required=True);ap.add_argument('--trial',action='store_true');args=ap.parse_args();rows=get_rows();groups,excluded=plan(rows,args.nights)
 planfile=P/('plan_'+args.nights[0]+'.json');planfile.write_text(json.dumps(dict(groups=groups,excluded=excluded),indent=2));todo=[]
 for g in groups:
  if g['missing']:print('MISSING',g['setup'],g['missing'],flush=True);continue
  todo+=prepare(g)
 if args.trial:todo=[next(s for s in todo if s['setup']==key)for key in dict.fromkeys(s['setup']for s in todo)]
 # Materialize each shared compressed donor once, before parallel workers.
 for donor in set(s['donor']for s in todo):
  src=Path(donor)
  if src.suffix=='.gz':
   cache=P/'raw_uncompressed'/src.name.removesuffix('.gz');cache.parent.mkdir(exist_ok=True);red.qa.copy_raw(src,cache)
 index=old_index();results=[]
 def safe(s):
  try:return worker(s,index)
  except Exception as e:
   print('FAILED',s['exposure'],traceback.format_exc(),flush=True);return dict(exposure=s['exposure'],status='exception',error=repr(e))
 with concurrent.futures.ThreadPoolExecutor(max_workers=2)as pool:
  for r in pool.map(safe,todo):results.append(r);print('RESULT',r['exposure'],r['status'],flush=True)
 (P/('results_'+args.nights[0]+('_trial'if args.trial else '')+'.json')).write_text(json.dumps(results,indent=2))
 bydst={}
 for r in results:
  if r['status']=='staged':bydst.setdefault(r['experiment'],[]).append(r)
 cases=[]
 for ds,rr in bydst.items():
  dst=Path(ds);label=dst.parent.name+'_'+dst.name;ccds=sorted(p.name for p in (dst/'pipeline_inputs/makee').iterdir());cfg=dict(base_path=str(dst/'pipeline_inputs'),dates=[''],ccds=ccds,target_label=label,allowed_base_exposures=[r['exposure']for r in rr],output_dir=str(dst/'outputs'),rv_mode='pixel_ccf',coadd_min_valid_fraction=.2,rv_regions={'ccd1':[[3925.,3975.]],'ccd2':[[5140.,5215.],[5800.,6000.]],'ccd3':[[6600.,7000.]]})
  if rr[0]['setup'].startswith('2026-09-18'):
   selected=json.load(open(R.parent/'desi/keck_2026B/direct_trace/selected_inputs_manifest.json'))
   preferred=next((x['exposure']for x in selected if x['target']==rr[0]['target']),None)
   if preferred:
    assert preferred in cfg['allowed_base_exposures'];cfg['allowed_base_exposures']=[preferred]
    (dst/'selection.json').write_text(json.dumps(dict(policy='retain previously requested best single exposure',selected=preferred,other_extractions_retained=[r['exposure']for r in rr if r['exposure']!=preferred]),indent=2))
  (dst/'config.json').write_text(json.dumps(cfg,indent=2));(dst/'input_manifest.json').write_text(json.dumps(rr,indent=2));cases.append(dict(target=label,experiment=str(dst)))
 if not args.trial:
  # Inputs were restaged; invalidate only our own completion stamps and rerun.
  for c in cases:
   dst=Path(c['experiment'])
   if (dst/'complete.json').exists():
    old=dst/'previous_completions';old.mkdir(exist_ok=True);shutil.move(dst/'complete.json',old/f'{len(list(old.iterdir()))}.json')
  recover_existing.all_cases(cases)
 (P/('pipeline_cases_'+args.nights[0]+'.json')).write_text(json.dumps(cases,indent=2))
if __name__=='__main__':main()
