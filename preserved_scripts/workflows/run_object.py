"""Run handle + postprocessing for an organized object/setup; no third step."""
from pathlib import Path
import argparse,json,sys
ROOT=Path(__file__).resolve().parents[2]
from project_layout import object_directories, resolve_object
p=argparse.ArgumentParser(description=__doc__);p.add_argument('object',nargs='?');p.add_argument('setup',nargs='?');p.add_argument('--list',action='store_true');p.add_argument('--reuse-trace-plots',action='store_true');args=p.parse_args()
if args.list:
 for obj in object_directories(ROOT):
  if obj.is_dir():print(str(obj.relative_to(ROOT/'objects')),', '.join(x.name for x in obj.glob('setup*')))
 raise SystemExit
if not args.object:p.error('Provide object and setup, or --list')
try:obj=resolve_object(ROOT,args.object)
except ValueError as e:p.error(str(e))
setups=list(obj.glob('setup*'));case=obj/args.setup if args.setup else setups[0]if len(setups)==1 else None
if case is None or not(case/'config.json').exists():p.error('Select one of the object setups')
sys.path.insert(0,str(ROOT.parent/'desi/HIRES_recovery_20261005'))
from recover_existing import one
one(case,runtime_overrides={'detector_trace_plots':False}if args.reuse_trace_plots else None)
