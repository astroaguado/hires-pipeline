import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'campaign_20261031'))
import reduction as b
from orientation import correct
P=b.R/'.support/campaigns_20261031_redfix';P.mkdir(exist_ok=True);old=b.P;b.P=P;b.red.R=P
rows=json.loads((old/'raw_inventory.json').read_text());groups,_=b.plan(rows,['2026-10-31'])
for group in groups:
 setup=group['setup']
 for kind in ['bias','flat','arc']:
  src=old/'masters'/setup/f'master_{kind}_raw.fits';correct(src,P/'masters'/setup/src.name)
 science=group['science'][0];obj=P/'oriented_raw'/(science['id']+'.fits');correct(science['file'],obj)
 donor=P/'masters'/setup/'trace_science_median.fits';correct(old/'masters'/setup/donor.name,donor)
 s=dict(exposure=science['id'],target=science['target'],night=setup,file=str(obj),donor=str(donor));print(b.red.run(s,'red'),flush=True)
