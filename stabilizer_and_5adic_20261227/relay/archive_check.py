#!/usr/bin/env python3
"""Audit the publication tree, then build or verify a deterministic archive.
Python 3.10+, standard library. No subprocesses, no execution of archived code.
"""
import argparse
import ast
from collections import Counter
from hashlib import sha256
from pathlib import Path
import gzip
import io
import json
import re
import sys
import tarfile

PREFIX="QUQUINT04_RELAY_20261227"
MAN="SHA256SUMS.relay"
ROOT=Path(__file__).resolve().parent
LIMIT=256*1024*1024
PAT=re.compile(r"^(?:base/)?[A-Za-z0-9_][a-zA-Z0-9_.-]*$")


def check(cond,what):
    if not cond:raise ValueError(what)


def pairs(items):
    a=dict(items)
    check(len(a)==len(items),"duplicate object member")
    return a


def reject(_):
    raise ValueError("non-integral JSON number")


def safe(k):
    return bool(PAT.fullmatch(k)) and not k.startswith("._") and k not in ("PROMPT.md","PROGRESS.md","CODEX_FINAL.md","codex.log")


def read_tree(root):
    a={}
    for p in sorted(root.rglob("*")):
        k=p.relative_to(root).as_posix()
        if p.is_dir():
            check(k=="base" and not p.is_symlink(),"unexpected directory")
            continue
        check(safe(k) and p.is_file() and not p.is_symlink(),"unexpected file")
        check(p.stat().st_size<=LIMIT,"unexpected size")
        a[k]=p.read_bytes()
    return a


def inventory(a,keys):
    return "".join(sha256(a[k]).hexdigest()+"  "+k+"\n" for k in sorted(keys)).encode()


def audit(a):
    check("SHA256SUMS.core" in a,"core manifest absent")
    rows=a["SHA256SUMS.core"].decode().splitlines()
    seen=set()
    for r in rows:
        h,k=r.split("  ",1)
        check(k in a and k not in seen and sha256(a[k]).hexdigest()==h,"core mismatch "+k)
        seen.add(k)
    check(len(seen)>=40,"short core list")
    modules=set(sys.stdlib_module_names)|{"__future__"}
    unresolved=set()
    outside=set()
    stats=Counter()
    for k,v in a.items():
        ext=k.split(".")[-1]
        stats[ext]+=1
        if k.endswith(".json.gz"):v=gzip.decompress(v)
        s=v.decode()
        if "@" in s:
            check(not re.search(r"[\w.+-]{1,96}@[\w.-]{1,192}\.[A-Za-z]{2,}",s),"address detected in "+k)
        if k.endswith((".json",".json.gz")):
            json.loads(s,object_pairs_hook=pairs,parse_float=reject,parse_constant=reject)
        if ext=="py":
            tree=ast.parse(s,filename=k)
            compile(tree,k,"exec",dont_inherit=True)
            for t in ast.walk(tree):
                if isinstance(t,ast.Import):names=[z.name.split(".")[0] for z in t.names]
                elif isinstance(t,ast.ImportFrom):names=[(t.module or "").split(".")[0]]
                else:continue
                for name in names:
                    if k=="base/purity13.py" and name=="flint":
                        print("Historical Arb script requires optional python-flint, excluded from standard replay.")
                        continue
                    leaf=name+".py"
                    if name not in modules and leaf not in a and "base/"+leaf not in a:
                        unresolved.add((k,leaf))
        if ext=="md":
            for target in re.findall(r'\[[^\]\n]*\]\(([^)\n]+)\)',s):
                target=target.split("#")[0]
                if not target:continue
                if target=="base/" and any(name.startswith(target) for name in a):continue
                if target.startswith(("../","http://","https://")):
                    outside.add(target)
                elif target not in a:unresolved.add((k,target))
            for leaf in re.findall(r"(?<![/a-zA-Z0-9_.-])([a-z][a-z0-9_]+\.py)\b",s):
                if leaf not in a and "base/"+leaf not in a:unresolved.add((k,leaf))
    print("core",len(seen),"md",stats["md"],"python",stats["py"],"assembly",stats["s"],
          "json",stats["json"],"json.gz",stats["gz"],"logs",stats["log"])
    print("historical or external reference count",len(outside))
    if unresolved:
        for k,name in sorted(unresolved):
            if safe(name):print("missing",k,name)
            else:print("unresolved reference in",k)
        raise ValueError("unresolved file references "+str(len(unresolved)))
    check(all(k in a for k in ("PAPER_SECTION_SYMMETRY.md","RAMIFICATION3.md","WILD_INERTIA.md",
                                 "FROBENIUS_EXACT.md","order3_direct.log","archive_check.py")),"required files")
    print("All listed core hashes match. JSON numbers are integers. No unresolved local links or imports.")


def build(a,dest):
    data=inventory(a,set(a)-{MAN})
    a[MAN]=data
    dest.with_name(MAN).write_bytes(data)
    with dest.open("wb") as file:
        with gzip.GzipFile(filename="",fileobj=file,mode="wb",mtime=0,compresslevel=5) as z:
            with tarfile.open(mode="w|",fileobj=z,format=tarfile.USTAR_FORMAT) as tf:
                for k,v in sorted(a.items()):
                    info=tarfile.TarInfo(PREFIX+"/"+k)
                    info.mtime=0
                    info.size=len(v)
                    info.mode=0o755 if k.endswith(".sh") else 0o644
                    tf.addfile(info,io.BytesIO(v))


def read_archive(path):
    out={}
    with tarfile.open(path,"r:gz") as tf:
        for ti in tf:
            check(ti.isfile() and ti.name.startswith(PREFIX+"/"),"archive path or type")
            k=ti.name[len(PREFIX)+1:]
            check(safe(k) and k not in out and 0<=ti.size<=LIMIT,"duplicate, invalid path or size")
            check(ti.mtime==ti.uid==ti.gid==0 and not ti.uname and not ti.gname,"metadata")
            out[k]=tf.extractfile(ti).read()
    check(out[MAN]==inventory(out,set(out)-{MAN}),"manifest mismatch")
    return out


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--tree",type=Path)
    p.add_argument("--build",action="store_true")
    p.add_argument("--archive",type=Path)
    ns=p.parse_args()
    check(not (ns.archive and (ns.tree or ns.build)),"incompatible flags")
    if ns.archive:
        path=ns.archive
        a=read_archive(path)
        audit(a)
    else:
        root=ns.tree or ROOT
        a=read_tree(root)
        audit(a)
        if not ns.build:
            if MAN in a:check(a[MAN]==inventory(a,set(a)-{MAN}),"tree manifest mismatch")
            print("Verified tree",len(a))
            return
        path=ROOT/(PREFIX+".tar.gz")
        build(a,path)
        b=read_archive(path)
        check(a==b,"roundtrip")
        audit(b)
    digest=sha256(path.read_bytes()).hexdigest()
    print("members",len(a),"content bytes",sum(map(len,a.values())),"archive bytes",path.stat().st_size)
    print("sha256",digest)
    if ns.build:path.with_name(path.name+".sha256").write_text(digest+"  "+path.name+"\n")
    print("VERIFIED complete byte comparison and manifest" if ns.build else "VERIFIED archive")


if __name__=="__main__":main()
