"""Survey-aware object discovery; canonical name and aliases remain independent of paths."""
import json,re
from pathlib import Path

def object_directories(root):
 root=Path(root)/'objects'
 return sorted({p.parent for pattern in ['*/identity.json','*/*/identity.json']for p in root.glob(pattern)})

def resolve_object(root,name):
 matches=[]
 for p in object_directories(root):
  d=json.loads((p/'identity.json').read_text())
  if name in [p.name,str(p.relative_to(Path(root)/'objects'))] or name in d.get('aliases',[]):matches.append(p)
 if len(matches)!=1:raise ValueError(f'Missing or ambiguous object: {name}')
 return matches[0]

def survey_for(name,identity):
 if name=='169389498':return 'Gaia_XP','Confirmed explicitly by user, 2026-10-10'
 if name.removeprefix('ye_') in ['396334850941933','396335108052767']:return 'Gaia_XP','Explicit user correction, 2026-10-26'
 if name=='2MASSJ0515-1754':return None,'Standalone, reduction only; user instruction 2026-10-31'
 if name=='J0815+4729':return None,'Standalone object, user instruction'
 if name.upper().startswith('DESIRE'):return 'DESIRES','DESIRE/DESIRES prefix, user instruction'
 sid=identity.get('gaia_dr3_source_id')
 if sid and name=='ye_'+str(sid):return 'Gaia_XP','Previously verified full Gaia DR3 identifier; user-defined category'
 if re.fullmatch(r'\d{4,5}',name)or name.upper().startswith(('DESI_','DESI-')):return 'DESI','4/5-digit name or explicit DESI prefix, user instruction'
 return 'Sin_clasificar','Insufficient evidence to assign a survey safely'
