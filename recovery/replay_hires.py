import json,re,ast,shlex,types,shutil,textwrap
from pathlib import Path
R=Path('/home/aguado/Desktop/HIRES_definitivo/recovery_20261204');T=R/'reconstructed';T.mkdir(exist_ok=True)
records=json.loads((R/'recovered_sources.json').read_text());bases={}
for r in sorted(records,key=lambda r:r['time']):bases[r['path']]=(r['time'],Path(r['file']))
seeds={'hires_handle_base.py':('2026-10-31T19:27:49',R/'disk_snapshots/hires_handle_base_before_loa_override.py'),'hires_postprocess.py':('2026-10-14T20:00:00',R/'disk_snapshots/hires_postprocess.py'),'hires_order_merge.py':('2026-10-14T20:00:00',R/'disk_snapshots/hires_order_merge.py'),'hires_synple_pipeline.py':('2026-06-08T20:23:03.097Z',R/'supplemental_baselines/hires_synple_pipeline.py'),'hires_exposure_coadd.py':('2026-10-14T22:46:00',R/'disk_snapshots/robust_coadd.py')}
seeds['hires_frozen_merge.py']=('2026-10-14T22:28:23',Path('/home/aguado/Desktop/HIRES_definitivo/documentation/overlap_rollout_20261014/source/hires_frozen_merge.py'))
seeds['hires_makee_recovery/edge_extract.py']=('2026-10-05T13:45:31.999Z',R/'supplemental_baselines/edge_extract.py')
seeds['hires_makee_recovery/staging.py']=('2026-10-08T23:59:59',R/'supplemental_baselines/staging.py')
bases.update(seeds)
for rel,(_,src) in bases.items():
 p=T/rel;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(src.read_bytes())
edits=json.loads((R/'edit_index.json').read_text());report=[]
class Halt(Exception):pass
# Evaluate only transformations in a memory-backed file. No real historical file access.
def replay(code,target,original):
 box={'text':original,'written':False}
 class VP:
  def __init__(self,x):self.x=str(x)
  def __truediv__(self,x):return VP(self.x+'/'+str(x))
  def __str__(self):return self.x
  def exists(self):return True
  def read_text(self,*a,**kw):
   if self.x.endswith('/'+target) or self.x==target:return box['text']
   raise Halt('Other file read')
  def read(self):return self.read_text()
  def write(self,s):return self.write_text(s)
  def write_text(self,s,*a,**kw):
   if not (self.x.endswith('/'+target) or self.x==target):raise Halt('Other file write')
   box.update(text=s,written=True);raise Halt('Written')
 tree=ast.parse(code)
 # Isolate the target-file editing block from unrelated science actions.
 starts=[]
 for i,node in enumerate(tree.body):
  if isinstance(node,(ast.Assign,ast.AnnAssign)) and any(isinstance(c,ast.Constant) and isinstance(c.value,str) and (c.value.endswith('/'+target) or c.value==target) for c in ast.walk(node)):
   starts.append(i)
 if starts:
  start=starts[0];imports=[n for n in tree.body[:start] if isinstance(n,(ast.Import,ast.ImportFrom)) and (getattr(n,'module','') in ['pathlib','re','json','textwrap'] or all(a.name in ['re','json','textwrap'] for a in getattr(n,'names',[])))];tree.body=imports+tree.body[start:]
  for i,node in enumerate(tree.body):
   if any(isinstance(c,ast.Call) and isinstance(c.func,ast.Attribute) and c.func.attr in ['write_text','write'] for c in ast.walk(node)):
    tree.body=tree.body[:i+1];break
 for n in ast.walk(tree):
  if isinstance(n,ast.Attribute) and n.attr.startswith('__'):raise ValueError('Unsafe attribute')
  if isinstance(n,(ast.FunctionDef,ast.ClassDef,ast.AsyncFunctionDef)):raise ValueError('Not a simple text edit')
 def imp(name,*args,**kwargs):
  if name=='pathlib':return types.SimpleNamespace(Path=VP)
  if name=='re':return re
  if name=='textwrap':return textwrap
  if name=='json':return json
  raise Halt('Unsupported import '+name)
 safe=dict(__import__=imp,open=lambda p,*a,**k:VP(p),str=str,len=len,range=range,list=list,dict=dict,tuple=tuple,set=set,enumerate=enumerate,zip=zip,int=int,float=float,min=min,max=max,sorted=sorted,print=lambda *a,**k:None,ValueError=ValueError,RuntimeError=RuntimeError,SystemExit=Halt,Exception=Exception)
 try:exec(compile(tree,'<historical-text-edit>','exec'),{'__builtins__':safe})
 except Halt:pass
 return box['text'],box['written']
def codes(body):
 for m in re.finditer(r"(?:python[\w/.-]*|/[^\s]+/python)\s+-\s*<<['\"]?(\w+)['\"]?\n(.*?)\n\1(?:\n|$)",body,re.S):yield m.group(2)
 if ' -c ' in body:
  try:
   tok=shlex.split(body);i=tok.index('-c');yield tok[i+1]
  except:pass
 # Stored helper scripts containing text edits, never execute their shell wrapper.
 for m in re.finditer(r"cat\s*>\s*/tmp/[^\s]+\.py\s*<<['\"]?(\w+)['\"]?\n(.*?)\n\1(?:\n|$)",body,re.S):yield m.group(2)
def patches(body):
 if body.startswith('*** Begin Patch'):yield body
 for m in re.finditer(r'apply_patch\(("(?:\\.|[^"\\])*")\)',body):
  try:yield json.loads(m.group(1))
  except:pass
def apply_patch(s,patch,target):
 parts=re.split(r'\*\*\* Update File: ([^\n]+)\n',patch)
 changed=False
 for i in range(1,len(parts),2):
  if not parts[i].endswith('/'+target):continue
  section=re.split(r'\*\*\* (?:End|Add|Delete|Update)',parts[i+1])[0]
  for hunk in re.split(r'^@@[^\n]*\n',section,flags=re.M)[1:]:
   lines=[l for l in hunk.splitlines() if l and l[0] in ' +-'];old='\n'.join(l[1:] for l in lines if l[0] in ' -');new='\n'.join(l[1:] for l in lines if l[0] in ' +')
   if old not in s:raise ValueError('Patch context absent')
   if s.count(old)!=1:raise ValueError('Patch context ambiguous')
   s=s.replace(old,new,1);changed=True
 return s,changed
for rel,(start,src) in bases.items():
 p=T/rel;s=p.read_text()
 for r in edits:
  if r['time']<=start or rel not in r['modules']:continue
  body=Path(r['file']).read_text();status=[]
  for code in codes(body):
   if rel not in code or not any(x in code for x in ['write_text','.write(']):continue
   try:
    new,written=replay(code,rel,s)
    if written:s=new;status.append('applied' if new!=p.read_text() else 'no_change')
    else:status.append('not_applied')
   except Exception as e:status.append(type(e).__name__+': '+str(e)[:100])
  for patch in patches(body):
   try:s,changed=apply_patch(s,patch,rel);status.append('patch_applied' if changed else 'other_patch')
   except Exception as e:status.append(str(e))
  if status:report.append(dict(module=rel,index=r['index'],time=r['time'],status=status))
  p.write_text(s)
 try:ast.parse(s)
 except Exception as e:report.append(dict(module=rel,syntax_error=str(e)))
(R/'replay_report.json').write_text(json.dumps(report,indent=2));(R/'baseline_sources.json').write_text(json.dumps({k:dict(time=v[0],source=str(v[1])) for k,v in bases.items()},indent=2))
print('Modules',len(bases),'replay entries',len(report))
for r in report:
 if any(x not in ['applied','patch_applied','other_patch','no_change'] for x in r.get('status',[])) or 'syntax_error' in r:print(r)
