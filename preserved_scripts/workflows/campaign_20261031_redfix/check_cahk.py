from pathlib import Path
import json,sys
P=Path('/home/aguado/Desktop/HIRES_definitivo/.support/campaigns_20261031_redfix');sys.path.insert(0,str(P.parents[2]/'HIRES_keck_shared'));import hires_handle_base as h,hires_native_rv as n
case=Path('/home/aguado/Desktop/HIRES_definitivo/objects/DESI/02421/setup01_b2x2_C5_e0.073_x0.014');cfg=h.build_config(**json.loads((case/'config.json').read_text()));h.apply_runtime_config(cfg);tree=h.inspect_makee_tree(Path(cfg['base_path']),cfg['dates'],cfg['ccds']);tree=h.filter_tree_to_allowed_exposures(tree,cfg['allowed_base_exposures']);spectra=h.load_all_spectra(tree);d=json.loads(next((case/'processed').glob('*rv_details.json')).read_text());aligned=h.apply_exposure_shifts(spectra,d['pixel_shifts'],d['reference_exposure']);out={}
templates={}
for role,keys in [('primary',{}),('secondary',dict(preset_key='rv_secondary_template_preset',dir_key='rv_secondary_template_dir'))]:
 name,folder,files=h.resolve_template_spec(cfg,**keys);templates[role]=h.load_ascii_template(Path(folder)/files['ccd1'])
for exp,payload in aligned.items():
 out[exp]={}
 for tag,regions in [('CaHK',[(3925,3975)]),('CaK',[(3925,3940)])]:
  parts=n.prepare(payload['ccd1'],regions,h.vacuum_to_air,20,80);out[exp][tag]={}
  for role,(w,f) in templates.items():out[exp][tag][role]=n.fit(parts,w,f,(-500,0),2)
 print(exp,{tag:{role:(r['rv'],r['error_scaled'],r['flags']) for role,r in vals.items()} for tag,vals in out[exp].items()},flush=True)
(P/'cahk_native_check.json').write_text(json.dumps(out,indent=2))
