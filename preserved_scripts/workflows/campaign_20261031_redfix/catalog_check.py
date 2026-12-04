import sys,json,csv
from pathlib import Path
from astropy.coordinates import SkyCoord
import astropy.units as u
P=Path('/home/aguado/Desktop/HIRES_definitivo/.support/campaigns_20261031_redfix');SH=P.parents[2]/'HIRES_keck_shared';sys.path.insert(0,str(SH));import hires_synple_catalog as c
rows=json.loads((P/'original_inventory.json').read_text());entries=[];results=[]
primary=c.load_catalog_rows(SH/'hires_synple_catalog_seed.csv');fallback=c.load_fallback_catalog_rows([SH/'catalogs/golden_marked.csv',SH/'catalogs/silver_marked.csv'])
for name in sorted({x['target'] for x in rows if x['obstype']=='Object'}):
 if name.startswith('2MASS'):continue
 r=next(x for x in rows if x['target']==name);coord=SkyCoord(r['ra'],r['dec'],unit=(u.hourangle,u.deg));label='ye_661469566820910464' if name=='ye_10464' else 'J0815+4729' if name=='J0815' else '02421' if name=='DESI02421' else name
 entries.append(dict(group_id=label,preferred_name=label,targname_field=name,ra_deg_mean=coord.ra.deg,dec_deg_mean=coord.dec.deg))
 try:
  row=c.resolve_row(label,primary,fallback_rows=fallback,object_coords=(coord.ra.deg,coord.dec.deg),match_radius_arcsec=1.);from dataclasses import asdict;results.append(dict(target=label,row=asdict(row)))
 except Exception as e:results.append(dict(target=label,error=str(e)))
with (P/'synthesis_inventory.csv').open('w') as f:
 wr=csv.DictWriter(f,fieldnames=list(entries[0]));wr.writeheader();wr.writerows(entries)
(P/'third_stage_catalog_check.json').write_text(json.dumps(results,indent=2));print(json.dumps(results,indent=2))
