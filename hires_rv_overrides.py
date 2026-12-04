"""Explicit catalogue RV adoption, disabled unless requested in object config."""
import copy,math

def adopt_loa(detail,match,reason,catalog_path=''):
 if not reason or not str(reason).strip():raise ValueError('LOA adoption requires an explicit reason')
 if not match or match.get('vrad') is None or not math.isfinite(float(match['vrad'])):raise ValueError('Explicit LOA adoption requested but no finite catalogue match exists')
 value=float(match['vrad']);out=copy.deepcopy(detail)
 if not out.get('exposures'):raise ValueError('No exposure/CCD measurements to override')
 if out.get('nightly_mean_overrides'):raise ValueError('Cannot combine nightly-mean and LOA overrides')
 for arms in out['exposures'].values():
  for info in arms.values():
   info['before_loa_override']=copy.deepcopy(info);info.update(chosen_rv=value,chosen_source='user_loa',anchor_rv=value,decision='explicit_user_loa_all_ccds')
 out['selection_policy_before_loa']=out.get('selection_policy');out['selection_policy']='explicit_user_loa_all_ccds';out['bad_rv_exposures']=[];out['global_ccd1_median']=value;out['loa_vrad']=value
 out['loa_sep_arcsec']=float(match['sep_arcsec'])
 out['loa_override']=dict(rv=value,reason=str(reason),catalog=str(catalog_path),sep_arcsec=float(match['sep_arcsec']),targetid=str(match.get('targetid','')),source_id=str(match.get('source_id','')),scope='All available exposures and CCDs; catalogue RV, not independent measurements')
 for key in ['rv_donor_exposure','rv_donor_value']:out.pop(key,None)
 return out
