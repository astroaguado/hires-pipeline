from pathlib import Path
import json,csv,collections
import numpy as np
from astropy.io import fits
R=Path('/home/aguado/Desktop/HIRES_definitivo');P=R/'.support/campaigns_20261031';cases=[Path(x) for x in json.loads((P/'cases.json').read_text())];out=[]
for case in cases:
 rec=dict(object=case.parent.name,setup=case.name,complete=(case/'complete.json').exists(),coadds=[],finals=[],plots={})
 for f in sorted((case/'processed').glob('*coadd_ccd*.fits')):
  with fits.open(f) as h:
   w=h['WAVE'].data;y=h['FLUX'].data;e=h['ERR'].data;g=np.isfinite(w+y+e)&(e>0);ha=g&(w>6550)&(w<6580)
   rec['coadds'].append(dict(file=f.name,orders=len(w),wave_min=float(w[g].min()),wave_max=float(w[g].max()),halpha_pixels=int(ha.sum()),exposures_max=int(h['NEXP'].data.max())))
 for f in sorted((case/'processed').glob('*final_ccd*.fits')):
  with fits.open(f) as h:rec['finals'].append(dict(file=f.name,extensions=[x.name for x in h],qa=h[0].header.get('QASTATUS'),maxewerr=h[0].header.get('MAXEWERR')))
 for pattern in ['*diagnostic.pdf','*merged_overview.png','*merged_features.png','*rv_strategy.txt']:rec['plots'][pattern]=[f.name for f in (case/'processed').glob(pattern)]
 out.append(rec)
(P/'product_audit.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
# Add current objects to the live classification index, retaining historical records.
f=R/'documentation/surveys/classification.json';rows=json.loads(f.read_text());names={x['name'] for x in rows}
for case in cases:
 root=case.parent;identity=json.loads((root/'identity.json').read_text())
 if identity['name'] not in names:rows.append(dict(name=identity['name'],survey=identity['survey'],reason=identity['survey_classification_reason'],old_path=str(root),path=str(root),relative_directory=str(root.relative_to(R/'objects'))))
f.write_text(json.dumps(rows,indent=2)+'\n')
with f.with_suffix('.csv').open('w') as stream:
 writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
(R/'documentation/surveys/object_list.txt').write_text('\n'.join(x['relative_directory'] for x in rows)+'\n')
