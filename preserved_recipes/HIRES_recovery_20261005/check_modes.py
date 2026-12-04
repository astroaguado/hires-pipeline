from pathlib import Path
import json,sys,concurrent.futures
import numpy as np
import recover_existing as r
R=Path(__file__).resolve().parent;old=R.parent/'keck_2025A/HIRES_sci_9103/reduction_from_raw_20260927';root=R/'validation_modes';root.mkdir(exist_ok=True)
model=next((old/'without_pixel_ccf/synple/synple_models').rglob('*.npz'));z=np.load(model);secondary=root/'synthetic_9103.asc';np.savetxt(secondary,np.column_stack([z['wave'],z['norm_r']]))
cases=[]
for mode in ['pixel_ccf','no_pixel_ccf','rv_native_first']:
 dst=root/mode;dst.mkdir(exist_ok=True)
 cfg=dict(base_path=str(old/'pipeline_inputs_halpha'),dates=[''],ccds=['ccd1'],target_label='9103_'+mode,allowed_base_exposures=['HI.20250502.27896.35'],output_dir=str(dst/'outputs'),rv_mode=mode,rv_regions={'ccd1':[[3925.,3975.]]},native_rv_template_files={'secondary':{'ccd1':str(secondary)}})
 (dst/'config.json').write_text(json.dumps(cfg,indent=2));cases.append(dict(target=mode,experiment=str(dst)))
r.all_cases(cases)
