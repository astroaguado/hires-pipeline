import json,re,ast,hashlib
from pathlib import Path
out=Path('/home/aguado/Desktop/HIRES_definitivo/recovery_20261204');out.mkdir(exist_ok=True);records=[]
for f in sorted(Path('/home/aguado/.codex/sessions').rglob('*.jsonl')):
 for num,line in enumerate(f.open(),1):
  if 'HIRES_keck_shared' not in line:continue
  try:r=json.loads(line);p=r.get('payload',{});s=p.get('arguments',p.get('input',''))
  except:continue
  if p.get('type') not in ['function_call','custom_tool_call']:continue
  cmds=[]
  try:
   obj=json.loads(s)
   if isinstance(obj,dict) and 'cmd' in obj:cmds.append(obj['cmd'])
  except:pass
  for m in re.finditer(r'\bcmd\s*:\s*("(?:\\.|[^"\\])*")',s):
   try:cmds.append(json.loads(m.group(1)))
   except:pass
  for cmd in cmds:
   for m in re.finditer(r"cat\s*>\s*([^\s]+)\s*<<['\"]?(\w+)['\"]?\n(.*?)\n\2(?:\n|$)",cmd,re.S):
    path,_,body=m.groups()
    if 'HIRES_keck_shared/' not in path or not path.endswith('.py'):continue
    rel=path.split('HIRES_keck_shared/',1)[1]
    if '..' in Path(rel).parts:continue
    try:ast.parse(body)
    except:continue
    stamp=r['timestamp'].replace(':','').replace('.','_');dest=out/'history'/stamp/rel;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_text(body+'\n');records.append(dict(path=rel,time=r['timestamp'],file=str(dest),source=str(f),line=num,kind='literal_heredoc'))
  # Full added files from apply_patch, extracted as data only.
  for m in re.finditer(r'\*\*\* Add File: ([^\n]+)\n(.*?)(?=\*\*\* (?:Add|Update|Delete|End)|$)',s,re.S):
   path,body=m.groups()
   if 'HIRES_keck_shared/' not in path or not path.endswith('.py'):continue
   body='\n'.join(x[1:] for x in body.splitlines() if x.startswith('+'))+'\n';rel=path.split('HIRES_keck_shared/',1)[1]
   if '..' in Path(rel).parts:continue
   try:ast.parse(body)
   except:continue
   stamp=r['timestamp'].replace(':','').replace('.','_');dest=out/'history'/stamp/rel;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_text(body);records.append(dict(path=rel,time=r['timestamp'],file=str(dest),source=str(f),line=num,kind='literal_added_file'))
(out/'recovered_sources.json').write_text(json.dumps(records,indent=2))
latest={}
for r in sorted(records,key=lambda r:r['time']):latest[r['path']]=r
for rel,r in latest.items():
 dest=out/'recovered'/rel;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(Path(r['file']).read_bytes())
print('Recovered full-source versions:',len(records),'unique files:',len(latest))
for k in sorted(latest):print(k)
