"""Apply the mass-test Gaia naming map, validated against local coordinates."""
from pathlib import Path
import csv,json,os,argparse
from astropy.coordinates import SkyCoord
import astropy.units as u
R=Path(__file__).resolve().parents[2];SH=R.parent/'HIRES_keck_shared';D=R/'documentation/gaia_names'
from project_layout import object_directories, resolve_object
def norm(s):return s.strip().lower().replace('_','')
def plan():
 mapping=list(csv.DictReader(open(SH/'prueba_masiva/y_object_gaia_renames.csv')))
 catalog=[]
 for f in(SH/'catalogs').glob('*marked.csv'):
  for x in csv.DictReader(open(f)):
   try:catalog.append((x['name'],float(x['raJ2000']),float(x['decJ2000']),str(f)))
   except (KeyError,ValueError):pass
 coords=SkyCoord([x[1]for x in catalog]*u.deg,[x[2]for x in catalog]*u.deg)
 rows=[]
 for obj in object_directories(R):
  p=obj/'identity.json'
  d=json.load(open(p));old=p.parent.name
  if old.startswith('ye_')and len(old.removeprefix('ye_'))>15:continue
  aliases={norm(n)for n in [old]+d.get('aliases',[])};matches=[m for m in mapping if norm(m['old_name'])in aliases]
  if len(matches)>1:raise ValueError(f'Ambiguous naming map: {old}')
  if matches:
   m=matches[0];rows.append(dict(old_name=old,new_name=m['new_name'].strip(),gaia_dr3_source_id=m['gaia_dr3_source_id'].strip(),separation_arcsec=float(m['dist_arcsec']),source=str(SH/'prueba_masiva/y_object_gaia_renames.csv'),method='existing_mass_test_mapping'));continue
  if not old.startswith(('ye','y')):continue
  sep=SkyCoord(d['ra']*u.deg,d['dec']*u.deg).separation(coords).arcsec;best=int(sep.argmin());close={catalog[i][0]for i in range(len(catalog))if sep[i]<2}
  if len(close)==1 and sep[best]<2:
   sid,ra,dec,src=catalog[best];rows.append(dict(old_name=old,new_name='ye_'+sid,gaia_dr3_source_id=sid,separation_arcsec=float(sep[best]),source=src,method='unique_local_catalog_coordinate_match_under_2arcsec'))
 for row in rows:
  row['old_path']=str(resolve_object(R,row['old_name']));row['new_path']=str(R/'objects/Gaia_XP'/row['new_name'])
 return rows

def apply(rows):
 assert len({x['new_name']for x in rows})==len(rows)
 paths={x['old_path']:x['new_path']for x in rows}
 labels={}
 # Validate all destinations before making any changes.
 for x in rows:
  assert Path(x['old_path']).is_dir();assert not Path(x['new_path']).exists()
 for x in rows:
  old=Path(x['old_path']);new=Path(x['new_path']);new.parent.mkdir(exist_ok=True)
  labels[new]={}
  for cfg in old.glob('*/config.json'):
   c=json.load(open(cfg));labels[new][c['target_label']]=x['new_name']+'_'+cfg.parent.name
  old.rename(new)
  q=new/'identity.json';d=json.load(open(q));d.update(name=x['new_name'],gaia_dr3_source_id=x['gaia_dr3_source_id'],gaia_identification=x,aliases=sorted(set(d['aliases']+[x['old_name'],x['new_name']])));q.write_text(json.dumps(d,indent=2))
 def replace_paths(s):
  for old,new in paths.items():s=s.replace(old+'/',new+'/')
  return s
 # Repair absolute references, including dependencies outside this collection.
 links=0
 for root in [R,R.parent/'desi',SH]:
  for base,dirs,files in os.walk(root,followlinks=False):
   for name in dirs+files:
    p=Path(base)/name
    if not p.is_symlink():continue
    target=os.readlink(p);new=replace_paths(target)
    if target!=new:p.unlink();p.symlink_to(new);links+=1
 # Update text metadata only, never FITS contents or raw observation identifiers.
 edited=0
 for base,dirs,files in os.walk(R,followlinks=False):
  dirs[:]=[n for n in dirs if n!='gaia_names'and n!='__pycache__']
  for name in files:
   p=Path(base)/name
   if p.is_symlink()or p.suffix not in ['.json','.csv','.txt','.md','.py']:continue
   try:s=p.read_text()
   except UnicodeError:continue
   updated=replace_paths(s)
   for old,new in paths.items():updated=updated.replace('objects/'+Path(old).name+'/', 'objects/'+Path(new).name+'/')
   # Current product names and run labels follow the new Gaia directory name.
   for obj,renames in labels.items():
    if p.is_relative_to(obj):
     for old,new in renames.items():updated=updated.replace(old,new)
   if updated!=s:p.write_text(updated);edited+=1
 for obj,renames in labels.items():
  for base,dirs,files in os.walk(obj,followlinks=False):
   for name in files:
    p=Path(base)/name
    for old,new in renames.items():
     if name.startswith(old):
      q=p.with_name(new+name[len(old):]);assert not q.exists();p.rename(q);break
 # Preserve the coordinate-based organization plan used by future batch runs.
 q=R/'.support/release_20261009/organization_plan.json';p=json.load(open(q));byold={r['old_name']:r for r in rows}
 for o in p['objects']:
  if o['name']in byold:
   x=byold[o['name']];o['aliases']=sorted(set(o['aliases']+[o['name'],x['new_name']]));o['name']=x['new_name']
 q.write_text(json.dumps(p,indent=2))
 return dict(objects_renamed=len(rows),links_updated=links,text_files_updated=edited)
if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--apply',action='store_true');args=parser.parse_args();D.mkdir(parents=True,exist_ok=True);rows=plan()
 if not rows:print('No pending Gaia renames');raise SystemExit
 (D/'rename_plan.json').write_text(json.dumps(rows,indent=2))
 print(json.dumps(rows,indent=2))
 if args.apply:
  result=apply(rows);(D/'applied.json').write_text(json.dumps(result,indent=2));print(result)
