#!/usr/bin/env python3
"""Replay the pinned development in a new directory. Uses the Python standard library."""
from pathlib import Path
import argparse, hashlib, json, os, re, shutil, subprocess, tempfile

HERE=Path(__file__).resolve().parent
manifest=json.loads((HERE/'manifest.json').read_text(encoding='utf-8'))
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--mathlib',type=Path,help='prebuilt mathlib4 checkout at the pinned commit')
p.add_argument('--lean',default='lean',help='Lean 4.33.1 binary')
p.add_argument('--only',choices=[g['id']for g in manifest['proofs']])
p.add_argument('--check-only',action='store_true',help='verify sources and manifest only')
args=p.parse_args()
groups=[g for g in manifest['proofs'] if not args.only or g['id']==args.only]
def require(ok,why):
    if not ok:raise SystemExit(why)
def check_file(g,s):
    root=HERE/g['directory'];name=s['file']
    require(re.fullmatch(r'[A-Za-z0-9_/]+\.lean',name) and not name.startswith('/'),'invalid name')
    q=root/name
    require(q.resolve()==q and HERE in q.parents,'source path')
    b=q.read_bytes()
    require(hashlib.sha256(b).hexdigest()==s['sha256'],'source digest mismatch: '+name)
    return b
for g in groups:
    for s in g['sources']:check_file(g,s)
    require(g['targets'] and all(t['module'].replace('.','/')+'.lean' in {u['file']for u in g['sources']} for t in g['targets']),'missing module')
    print(g['id'],len(g['sources']),'source hashes OK',flush=True)
if args.check_only:raise SystemExit(0)
require(args.mathlib is not None,'provide --mathlib or --check-only')
mathlib=args.mathlib.resolve()
lib=Path('.lake/build/lib/lean')
deps=[mathlib/lib]+[mathlib/'.lake/packages'/q/lib for q in ('LeanSearchClient','Qq','aesop','batteries','importGraph','plausible','proofwidgets')]
require((deps[0]/'Mathlib.olean').is_file() and all(p.is_dir() for p in deps),'missing prebuilt dependencies')
if (mathlib/'.git').exists():
    rev=subprocess.check_output(['git','-C',str(mathlib),'rev-parse','HEAD'],text=True).strip()
    require(rev==manifest['mathlib'],'wrong Mathlib checkout')
else:
    print('No git metadata. Verify the Mathlib revision independently:',manifest['mathlib'],flush=True)
lean=shutil.which(args.lean)
require(lean,'lean not found')
lean=os.path.abspath(lean)
version=subprocess.check_output([lean,'--version'],text=True,cwd=HERE).strip()
require('version '+manifest['lean']+',' in version and manifest['leanCommit'] in version,'wrong compiler: '+version)
allowed={'propext','Classical.choice','Quot.sound'}
for g in groups:
    with tempfile.TemporaryDirectory(prefix='lean-replay-') as tmp:
        root=Path(tmp);out=root/'build';out.mkdir()
        (root/'lean-toolchain').write_bytes((HERE/'lean-toolchain').read_bytes())
        env={**os.environ,'LEAN_PATH':os.pathsep.join(map(str,[out,*deps])),'LEAN_NUM_THREADS':'1'}
        flags=[lean,'-j1','-t0','-M6144']
        for s in g['sources']:
            path=root/s['file'];path.parent.mkdir(parents=True,exist_ok=True)
            path.write_bytes(check_file(g,s))
            dest=(out/s['file']).with_suffix('.olean');dest.parent.mkdir(parents=True,exist_ok=True)
            subprocess.run([*flags,'-o',str(dest),s['file']],env=env,cwd=root,check=True)
        for i,t in enumerate(g['targets']):
            name=t['name'];probe='Inspect'+str(i)+'.lean'
            (root/probe).write_text('import Lean\nimport '+t['module']+'\nset_option pp.proofs true\nset_option pp.deepTerms true\nset_option pp.proofs.threshold 10000000\nset_option pp.maxSteps 10000000\n#check '+name+'\n#print axioms '+name+'\n',encoding='utf-8')
            proc=subprocess.run([*flags,'--json',probe],env=env,cwd=root,capture_output=True,text=True)
            require(proc.returncode==0,proc.stdout+proc.stderr)
            msgs=[json.loads(l)for l in proc.stdout.splitlines() if l]
            require(len(msgs)==2 and all(m['severity']=='information'for m in msgs),'unexpected diagnostics: '+proc.stdout)
            sig,ax=(m['data']for m in msgs)
            require(sig==t['check'],'statement mismatch: '+sig)
            match=re.fullmatch(re.escape("'"+name+"' depends on axioms:")+r'\s*\[([^\]]+)\]',ax)
            require(match or ax=="'"+name+"' does not depend on any axioms",ax)
            actual=set(a.strip()for a in match[1].split(',')) if match else set()
            require(actual==set(t['axioms']) and actual<=allowed,ax)
            print(sig,ax,sep='\n',flush=True)

