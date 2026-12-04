#!/usr/bin/env python3
"""Primary HIRES third stage: MKK/Synple LTE iron excitation/ionization analysis.
Derives stellar parameters from Fe lines; catalog parameters are not required.
Runs in processed/analysis with existing input and scientific validation gates.
The catalog-based hires_synple_pipeline.py is an explicit secondary alternative.
"""
import argparse,subprocess,sys,os,json,hashlib
from pathlib import Path
def chemical_fingerprints(experiment):
 import numpy as np
 import pandas as pd
 from astropy.io import fits
 import matplotlib.pyplot as plt
 catalog=Path('/home/aguado/Desktop/pisn/pigs/ye_36160/chemical_abundances')
 sys.path.insert(0,str(catalog))
 import plot_chemical_fingerprint as fp
 import plot_chemical_fingerprint_HE1327 as hp
 p=experiment.resolve();config=json.loads((p/'analysis_config.json').read_text());par=json.loads((p/'parameters_LTE.json').read_text());name=config['object']
 summary=json.loads((p/'element_abundances_summary.json').read_text())['results'];detail=json.loads((p/'element_abundances_lines.json').read_text())
 symbols='H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu'.split();zs={el:i+1 for i,el in enumerate(symbols)}
 rows=[]
 for el in sorted(set(r['element'] for r in summary)|{'Fe'},key=lambda el:zs[el]):
  good=next((x for x in summary if x['element']==el and x.get('n',0)>0),None)
  if el=='Fe':ax=par['FeI'];sun=par['solar_Fe'];ul=False;err=par.get('FeH_internal_error',par.get('internal_uncertainties',{}).get('FeH_dex',np.nan));n=par['n_feI']
  elif good:ax=good['A_X'];sun=ax-good['X_H'];ul=False;err=good['internal_error'];n=good['n']
  else:
   limits=[x for x in detail if x['element']==el and x.get('A_X_upper_3sigma') is not None and x.get('core_coverage_ok',False) and x['status']=='upper_limit_or_unreliable']
   if not limits:continue
   best=min(limits,key=lambda x:x['A_X_upper_3sigma']);ax=best['A_X_upper_3sigma'];sun=best['A_X']-best['X_H'];ul=True;err=np.nan;n=len(limits)
  rows.append(dict(species=el,Z=zs[el],A_X_solar=sun,A_X_LTE=ax,A_X_LTE_uplim=ul,A_X_NLTE=np.nan,A_X_NLTE_uplim=False,error_internal=err,n_lines=n,quality='experimental_LTE',source=str(p)))
 table=pd.DataFrame(rows);table.to_csv(catalog/'stars'/f'{name}.csv',index=False)
 table['X_H']=table.A_X_LTE-table.A_X_solar;feh=float(table.loc[table.species=='Fe','X_H'].iloc[0]);table['X_Fe']=table.X_H-feh;table.to_csv(p/'abundances_summary.csv',index=False)
 reference=pd.read_csv(catalog/'stars'/hp.HE1327['file']);zunion=sorted((set(table.Z)|set(reference.Z))-{3});fp.ELEMENTS=[(z,symbols[z-1]) for z in zunion]
 registry={name:dict(label=name+' (LTE)',file=f'{name}.csv',overrides={int(r['Z']):r['species'] for r in rows},color='#111111',marker='o'), 'HE1327-2326':dict(hp.HE1327,color='#D62728',marker='^',connect_missing=True)}
 patterns={key:fp.build_star_pattern(info) for key,info in registry.items()}
 for pat in patterns.values():
  iron=float(pat.loc[pat.Z==26,'XH_LTE'].iloc[0]);pat['XFe_LTE']=pat.XH_LTE-iron
 fig,axs=plt.subplots(2,1,figsize=(14,11))
 for ax,col,label in zip(axs,['XFe_LTE','XH_LTE'],['[X/Fe]','[X/H]']):
  top=max(float(np.nanmax(v[col])) for v in patterns.values())+.7
  fp.plot_pattern(patterns,col,'LTE_uplim','',None,ylim_top=top,stars=registry,ax=ax,ylabel=label,legend=False)
 handles,labels=axs[0].get_legend_handles_labels();fig.legend(handles,labels,loc='lower center',ncol=2,frameon=False);fig.suptitle(name+' — LTE chemical fingerprint');fig.tight_layout(rect=(0,.04,1,.97),h_pad=3)
 fig.savefig(p/'chemical_fingerprint_LTE.pdf',bbox_inches='tight');fig.savefig(p/'chemical_fingerprint_LTE.png',dpi=150,bbox_inches='tight');plt.close(fig)
 # Readable results include applied RVs, not a new RV determination.
 def num(value,dec=3):
  try:return f'{float(value):.{dec}f}'
  except (TypeError,ValueError):return str(value)
 text=[name+' — LTE RESULTS','='*65]
 fixed=config.get('fixed_parameters');errors=par.get('internal_uncertainties',{})
 text += [f"Teff = {par['Teff']:.0f} K"+(" (fixed by user)" if fixed else f"; internal sigma = {num(errors.get('Teff_K','not available'),0)} K"),f"log g = {par['logg']:.3f}"+(" (fixed by user)" if fixed else f"; internal sigma = {num(errors.get('logg_dex','not available'))} dex"),f"[Fe/H] atmosphere = {par['FeH']:.3f}; Fe I mean = {feh:.3f}",f"Microturbulence = {par['xi']:.3f} km/s (semiempirical)",'LTE; elemental uncertainties are internal, conditional on the adopted atmosphere.','No independent excitation/ionization equilibrium is claimed for fixed parameters.' if fixed else 'Atmospheric parameters from LTE iron excitation/ionization equilibrium.','', 'RADIAL VELOCITIES APPLIED BY HANDLE (km/s)']
 source=Path(config['source']);headers=[]
 for f in sorted(source.glob('*final_ccd*.fits')):
  hdr=fits.getheader(f);headers.append(hdr)
 if headers:
  hdr=headers[0]
  for i in [1,2,3]:text.append(f"CCD{i}: {num(hdr.get('RV_CCD'+str(i),'not recorded'))}")
  text.append(f"LOA reference: {num(hdr.get('LOAVRAD','not recorded'))}")
  for i in range(1,int(hdr.get('RVNEXP',0))+1):
   prefix=f'RV EXP {i:02d}';text.append(str(hdr.get(prefix+' NAME',i))+': '+', '.join(f"CCD{k}={num(hdr.get(prefix+f' CCD{k} CHO','not recorded'))}" for k in [1,2,3]))
 text+=['','ELEMENTAL ABUNDANCES (upper limits: <, formal 3 sigma)','Element       A(X)       [X/H]     [X/Fe]    sigma(A)     N']
 for r in table.to_dict('records'):
  mark='<' if r['A_X_LTE_uplim'] else ' ';err='--' if not np.isfinite(r['error_internal']) else f"{r['error_internal']:.3f}"
  text.append(f"{r['species']:<9} {mark}{r['A_X_LTE']:8.3f} {mark}{r['X_H']:8.3f} {mark}{r['X_Fe']:8.3f} {err:>10} {r['n_lines']:5d}")
 missing=[r['element'] for r in summary if r['element'] not in set(table.species)];text+=['','No reliable abundance or valid limit: '+', '.join(missing),'For non-detections the most restrictive valid line limit is listed.','N = accepted lines for detections; available valid limits for non-detections.','All individual fits, limits and quality flags: element_abundances_lines.csv.','Li is reported in this table but excluded from the chemical fingerprint.','O/Na/K: check NLTE, telluric, sky and interstellar contamination.','CH: conditional on adopted oxygen and isotope mixture. HFS/isotopes: see line flags.']
 if config.get('synthesis_background_A'):
  text.append('Synthesis background A(X): '+str(config['synthesis_background_A']))
  text.append('Atmospheric structure remains the alpha-enhanced MKK model; it has not been recomputed with the fitted carbon enrichment. Abundances are conditional LTE results.')
 for r in summary:
  if r['status']=='conflicting_line_constraints':text.append(f"{r['element']}: candidate A(X)={r['A_X_candidate']:.3f} not adopted; inconsistent with other line limits. The table shows a limit, not a detection.")
 (p/'results.txt').write_text('\n'.join(text)+'\n')
 print('Wrote',p/'chemical_fingerprint_LTE.pdf','and',p/'results.txt')

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--experiment',type=Path,required=True)
parser.add_argument('--stage',choices=['all','measurements','equilibrium','validation','abundances','fingerprints'],default='all')
a=parser.parse_args();p=a.experiment.resolve()
if 'analysis' not in p.parts:parser.error('The experiment must be inside an analysis directory')
config=p/'analysis_config.json'
if not config.exists():parser.error('Missing analysis_config.json')
c=json.loads(config.read_text())
if not c.get('xp_batch_prepared') and c.get('object') not in ['ye_81632','DESI83069']:raise SystemExit('This pilot is validated only for ye_81632; adapt and validate the line selection before another object.')
source=Path(c['source']);provenance=p/'input_provenance.json'
if provenance.exists():
 old=json.loads(provenance.read_text())
 for name,expected in old['files'].items():
  actual=hashlib.sha256((source/name).read_bytes()).hexdigest()
  if actual!=expected:raise SystemExit('Input FITS changed: '+name+'. Create a new experiment to avoid stale caches.')
env=os.environ.copy();env['MPLCONFIGDIR']='/tmp/hires_recovery_mpl';env['OPENBLAS_NUM_THREADS']='1';env['HIRES_ANALYSIS_DIR']=str(p)
blocks={'measurements':['initial_atmosphere.py','input_qa.py','measure_lines.py','build_line_list.py','synthesis.py','check_blends.py','prepare_hfs.py'],'equilibrium':['equilibrium.py','plot_equilibrium.py'],'validation':['check_blends.py --final','final_response.py','refine_after_blends.py','validate_equilibrium.py','plot_equilibrium.py','plot_iron_profiles.py'],'abundances':['element_synthesis.py','element_synthesis.py --refine','element_synthesis.py --use-refined','final_spectrum.py','apply_chemical_blend_mask.py','validate_equilibrium.py','plot_equilibrium.py','plot_iron_profiles.py','write_results.py','finalize_products.py']}
if c.get('fixed_parameters'):
 blocks['equilibrium']=['equilibrium.py','plot_iron_profiles.py']
 blocks['validation']=[]
 blocks['abundances']=['prepare_hfs.py','element_synthesis.py','element_synthesis.py --refine','element_synthesis.py --use-refined','final_spectrum.py','plot_iron_profiles.py']
if c.get('xp_batch_prepared'):
 blocks['abundances']=[x for x in blocks['abundances'] if x!='write_results.py']
for stage,scripts in blocks.items():
 if a.stage not in ['all',stage]:continue
 for script in scripts:
  print('RUN',script,flush=True);log=p/'logs';log.mkdir(exist_ok=True)
  with (log/(script+'.log')).open('a') as f:subprocess.run([sys.executable,'-u',str((p/script.split()[0]) if (p/script.split()[0]).exists() else Path(__file__).parent/'iron_lte_modules'/script.split()[0]),*script.split()[1:]],cwd=p,env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
if a.stage in ['all','abundances','fingerprints']:chemical_fingerprints(p)
print('Requested stages finished. Read quality flags before adopting results.')
