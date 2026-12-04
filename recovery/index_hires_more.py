import json,re
from pathlib import Path
out=Path('/home/aguado/Desktop/HIRES_definitivo/recovery_20261204');ed=out/'edit_history';ed.mkdir(exist_ok=True);records=json.loads((out/'edit_index.json').read_text());known={(r['time'],Path(r['file']).read_text()) for r in records}
for f in sorted(Path('/home/aguado/.codex/sessions').rglob('*.jsonl')):
 for num,line in enumerate(f.open(),1):
  if 'HIRES_keck_shared' not in line:continue
  try:r=json.loads(line);p=r.get('payload',{});s=p.get('arguments',p.get('input',''))
  except:continue
  if p.get('type') not in ['function_call','custom_tool_call'] or r.get('timestamp','')>='2026-12-04':continue
  cmds=[]
  try:
   ob=json.loads(s)
   if 'cmd' in ob:cmds.append(ob['cmd'])
  except:pass
  for m in re.finditer(r'\bcmd\s*:\s*("(?:\\.|[^"\\])*")',s):
   try:cmds.append(json.loads(m.group(1)))
   except:pass
  snippets=[]
  if '*** Begin Patch' in s:snippets.append(('patch',s))
  for cmd in cmds:
   if not any(x in cmd for x in ['write_text','write_bytes','.write(','apply_patch','cp ','sed -i','perl -','cat >','cat>']):continue
   snippets.append(('command',cmd))
  for kind,body in snippets:
   
   if (r['timestamp'],body) in known:continue
   known.add((r['timestamp'],body))
   idx=max([x['index'] for x in records],default=9999)+1;dest=ed/f'{idx:04}_{kind}.txt';dest.write_text(body)
   records.append(dict(index=idx,time=r['timestamp'],file=str(dest),source=str(f),line=num,kind=kind,modules=sorted(set(re.findall(r'(?:HIRES_keck_shared/)([\w/]+\.py)',body)))))
records.sort(key=lambda r:r['time']);(out/'edit_index.json').write_text(json.dumps(records,indent=2));print('Edit records',len(records))
from collections import Counter
print(Counter(m for r in records for m in r['modules']).most_common(25))
