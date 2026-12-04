import json,re,ast,shutil
from pathlib import Path
out=Path('/home/aguado/Desktop/HIRES_definitivo/recovery_20261204');records=json.loads((out/'recovered_sources.json').read_text())
for f in sorted(Path('/home/aguado/.codex/sessions').rglob('*.jsonl')):
 for num,line in enumerate(f.open(),1):
  if 'hires_' not in line or 'write_text' not in line:continue
  try:r=json.loads(line);p=r.get('payload',{});s=p.get('arguments',p.get('input',''))
  except:continue
  if p.get('type') not in ['function_call','custom_tool_call']:continue
  cmds=[]
  try:
   ob=json.loads(s)
   if 'cmd' in ob:cmds.append(ob['cmd'])
  except:pass
  for m in re.finditer(r'\bcmd\s*:\s*("(?:\\.|[^"\\])*")',s):
   try:cmds.append(json.loads(m.group(1)))
   except:pass
  for cmd in cmds:
   for m in re.finditer(r"<<['\"]?(\w+)['\"]?\n(.*?)\n\1(?:\n|$)",cmd,re.S):
    try:tree=ast.parse(m.group(2))
    except:continue
    paths={};literals={}
    for node in tree.body:
     if isinstance(node,ast.Assign) and len(node.targets)==1 and isinstance(node.targets[0],ast.Name):
      name=node.targets[0].id
      try:literals[name]=ast.literal_eval(node.value)
      except:pass
      if isinstance(node.value,ast.Call) and getattr(node.value.func,'id','')=='Path' and node.value.args:
       try:paths[name]=ast.literal_eval(node.value.args[0])
       except:pass
     if isinstance(node,ast.Expr) and isinstance(node.value,ast.Call):
      call=node.value
      if not isinstance(call.func,ast.Attribute) or call.func.attr!='write_text' or not call.args:continue
      path=paths.get(getattr(call.func.value,'id',''),'')
      if not Path(path).name.startswith('hires_') or not path.endswith('.py'):continue
      try:body=literals[call.args[0].id] if isinstance(call.args[0],ast.Name) else ast.literal_eval(call.args[0]);ast.parse(body)
      except:continue
      stamp=r['timestamp'].replace(':','').replace('.','_');rel=Path(path).name;dest=out/'history'/stamp/rel;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_text(body);records.append(dict(path=rel,time=r['timestamp'],file=str(dest),source=str(f),line=num,kind='literal_write_text'))
latest={}
for r in sorted(records,key=lambda r:r['time']):latest[r['path']]=r
for rel,r in latest.items():
 dest=out/'recovered'/rel;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(Path(r['file']).read_bytes())
(out/'recovered_sources.json').write_text(json.dumps(records,indent=2));print('Total source versions',len(records),'unique files',len(latest));print('\n'.join(sorted(latest)))
# Preserve independent on-disk snapshots separately, without asserting they are current.
copies=[Path('/home/aguado/Desktop/HIRES_definitivo/.support/campaigns_20261031_redfix/hires_handle_base_before_loa_override.py'),Path('/home/aguado/Desktop/HIRES_definitivo/documentation/overlap_rollout_20261014/source/hires_postprocess.py'),Path('/home/aguado/Desktop/HIRES_definitivo/documentation/overlap_rollout_20261014/source/hires_order_merge.py'),Path('/home/aguado/Desktop/desi/keck_2025A/HIRES_sci_9103/hires_synple_pipeline.py')]
for src in copies:
 dest=out/'disk_snapshots'/src.name;dest.parent.mkdir(exist_ok=True);shutil.copy2(src,dest)
