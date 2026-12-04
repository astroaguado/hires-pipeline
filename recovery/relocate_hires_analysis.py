from pathlib import Path
import json,shutil
root=Path('/home/aguado/Desktop/HIRES_definitivo');oldroot=root/'analysis';mapping={}
for name in ['ye_81632_iron_equilibrium','DESI83069_iron_equilibrium']:
 old=oldroot/name;c=json.loads((old/'analysis_config.json').read_text());new=Path(c['source'])/'analysis'
 if new.exists():raise RuntimeError('Destination already exists '+str(new))
 mapping[str(old)]=str(new);old.rename(new)
for new in mapping.values():
 p=Path(new)
 for f in p.rglob('*'):
  if f.is_file() and f.suffix in ['.json','.py','.md','.txt','.csv']:
   try:s=f.read_text()
   except UnicodeError:continue
   old=s
   for a,b in mapping.items():s=s.replace(a,b)
   if s!=old:f.write_text(s)
launcher=oldroot/'hires_iron_equilibrium_pipeline.py';s=launcher.read_text()
for a,b in mapping.items():s=s.replace(a,b)
launcher.write_text(s);launcher.rename(root/'scripts/base/hires_iron_equilibrium_pipeline.py')
Path('/tmp/hires_analysis_paths.json').write_text(json.dumps(mapping,indent=2));print(json.dumps(mapping,indent=2))
