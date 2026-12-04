"""Rebuild patched binaries using installed MAKEE libraries; originals untouched."""
from pathlib import Path
import argparse,subprocess,json,hashlib
p=argparse.ArgumentParser();p.add_argument('--makee-dir',type=Path,default=Path('/home/aguado/makee2018'));args=p.parse_args()
r=Path(__file__).resolve().parent;build=r/'build';build.mkdir(exist_ok=True);commands=[]
for mode,source in [('measured_trace','eeu2_measured.f'),('edge','eeu2_edge.f')]:
 objects=[]
 for stem,src in [('eeu0','eeu0.f'),('eeu2',source)]:
  obj=build/f'{stem}_{mode}.o';cmd=['gfortran','-std=legacy','-O2','-fno-automatic',f'-I{args.makee_dir}/EE','-c',str(r/'source'/src),'-o',str(obj)];commands.append(cmd);subprocess.run(cmd,check=True);objects.append(str(obj))
 cmd=['gfortran','-std=legacy','-O2','-fno-automatic',f'-I{args.makee_dir}/EE',str(args.makee_dir/'EE/makee.f'),*objects,str(args.makee_dir/'EE/harua'),str(args.makee_dir/'UA/ua'),'-L/lib','-lcpgplot','-lpgplot','-lX11','-lpng','-o',str(build/f'makee_{mode}')];commands.append(cmd);subprocess.run(cmd,check=True)
(build/'commands.json').write_text(json.dumps(commands,indent=2));(build/'sha256.json').write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest()for p in build.glob('makee_*')},indent=2))
print('Built in',build,'; active bin/ unchanged.')
