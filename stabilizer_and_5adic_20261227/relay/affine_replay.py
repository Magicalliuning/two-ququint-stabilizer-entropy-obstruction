#!/usr/bin/env python3
"""Bound supplement: raw Weyl pairings for all final candidates and
portable, full-exponent replays of deterministic samples. No native code.
The main full-domain replay remains affine_full.py.
"""
from pathlib import Path
from hashlib import sha256
from itertools import product
from collections import Counter
import argparse
import sys
import json
import importlib.util
# Explicit source import even beside an optional native library of the same stem.
spec=importlib.util.spec_from_file_location("affine_source",Path(__file__).with_name("affine_full.py"))
src=importlib.util.module_from_spec(spec)
spec.loader.exec_module(src)
Data,Packed,build_keys,HALF=src.Data,src.Packed,src.build_keys,src.HALF
from cycle_finalists import (times,add,emit,power20,load_strict_json,
                             ZERO,ONE,TWO,verify,check,ROOT)
from local3 import MUL,NEG,ETA,ROOTS,I
from shear_diag import BETA

INPUTS=(
("affine_shear.json","0dff74fa3bab46a516e1bd8ee99df20e49e733e2874e3f939d498747cd00e89a"),
("affine_full.json","c034c8c07fcf348b467b92966ab1e030a1d35035855bbc678c437bcf852410e4"),
("affine_full_transpose.json","c04551086ae1089275b5d9157030e14561cc0c07ca511911e44cfda7d78e76c9"))
SHIFTS=list(product(I,repeat=2))
INDEXES=tuple(range(0,2370,197))+(2369,)


def read(raw,digest):
    check(sha256(raw).hexdigest()==digest,"input digest")
    return load_strict_json(raw.decode("utf-8"))


def negative(raw,digest):
    for label,bad in (("whitespace",b" "+raw),("row",raw.replace(b'"rows":[',b'"rows":[0,',1)),
                      ("key",b'{"x":2,'+raw[1:]),("trim",raw[:-1])):
        check(bad!=raw,"changed input")
        try:read(bad,digest)
        except ValueError:print("REJECT digest",label)
        else:raise RuntimeError(label)
    for bad in ('{"x":2,"x":3}','{"t":[{"x":0,"x":2}]}','[true]','[false]','[NaN]',
                '[Infinity]','[-Infinity]','[0.0]','[1e3]'):
        try:load_strict_json(bad)
        except ValueError:print("REJECT syntax",bad)
        else:raise RuntimeError(bad)


def times_scalar(c,z):
    return bytes(MUL[c][t] for t in z)


def grid(v):
    # Compute Frobenius powers from the polynomial ring, without D tables.
    row=list(map(emit,v))
    out=[]
    for i in I:
        out.extend(row[(s-i*(i-1)//2)%5] for s in I)
        row=[power20(a,729) for a in row]
    check(row==list(map(emit,v)),"tau period")
    return out


def rawtest(p,x,y,transpose):
    for j in I:
        check(times(emit(x[j]),emit(y[j]))==emit((p[j],0)),"true diagonal")
        if transpose:check(power20(emit(x[j]),243)==emit(y[j]),"true conjugate")
        else:check(x[j][1]==y[j][1]==0,"real pair")
    f,g=grid(x),grid(y)
    values={}
    for d in I:
        row=[times(f[5*i+s],g[5*i+(s+d)%5]) for i,s in SHIFTS]
        for t,k in SHIFTS:
            h=ZERO
            for j,(i,s) in enumerate(SHIFTS):
                tag=(i*t+(s+3*d)*k)%5
                h=add(h,bytes(ROOTS[tag][v] for v in row[j]))
            values[d,t,k]=h
    check(values[0,0,0]==ONE,"trace")
    errors=[]
    for d,t,k in product(range(3),I,I):
        if not (d or t or k):continue
        h=values[d,t,k]
        b=values[-d%5,-t%5,-k%5]
        q=times(h,b)
        if q!=TWO:
            check(d==2,"earlier failed physical step")
            errors.append([d,t,k,list(h),list(b),list(q)])
    check(errors,"no second-step failure")
    return len(errors),errors[0]


def test(trans,cert,base,verbose):
    d=Data(trans)
    mode="transpose" if trans else "ordinary"
    check(cert["type"]==mode and cert["width"]==d.width and cert["generator"]==list(d.g)
          and cert["normal"]==list(d.B.e),"configuration")
    keys=build_keys(d.B,base["rows"])
    search=Packed(d)
    check(len(keys)==cert["diagonal"] and len(cert["rows"])==len(d.orbits)==2370,"dimensions")
    stats=[0]*5
    weights=[0]*5
    sample=[]
    records=[]
    for idx,(row,(q,m)) in enumerate(zip(cert["rows"],d.orbits)):
        col,mass,k,obs,hits=row
        check(bytes(col)==q and mass==m and obs[0]==HALF*d.width and obs[2:]==[len(hits),0,0],
              "orbit metadata")
        theta,ex=d.theta(q)
        check(k==ex,"lift")
        for j in I:
            stats[j]+=obs[j]
            weights[j]+=2*mass*obs[j]
        if idx in INDEXES:
            n,h=search.run(d.linear(theta),k,HALF,keys)
            check(n==obs[1] and [list(t) for t in h]==[v[:3] for v in hits],"portable complete slice")
            sample.append([idx,n,len(h)])
        if hits:
            tab=d.linear(theta)
            seen=set()
            for e,j,code,sign,p,x,y,second,final in hits:
                check(keys[code]==bytes(p) and 0<=e<HALF and 0<=j<d.width and (e,j) not in seen,
                      "key and index")
                seen.add((e,j))
                check(sign in (1,2) and not second and not final,"termination")
                z,b=d.rows(d.offsets(tab,k,e),j)
                for a in I:
                    t=(a+1)%5
                    check(times(emit(x[a]),emit(y[t]))==times_scalar(sign,emit(z[a])) and
                          times(emit(y[a]),emit(x[t]))==times_scalar(sign,emit(b[a])),"factor provenance")
                n,err=rawtest(p,x,y,trans)
                records.append([idx,e,j,n,err])
        if verbose and idx%400==0:
            print(mode,idx,len(records),file=sys.stderr,flush=True)
    check(stats==cert["counts"] and weights==cert["weighted"],"totals")
    check(len(records)==(422 if trans else 188),"raw count")
    return dict(mode=mode,totals=stats,weighted=weights,sample=sample,
                histogram=sorted([a,b] for a,b in Counter(t[3] for t in records).items()),
                failures=records)


def run(tamper,verbose):
    raw=[(ROOT/name).read_bytes() for name,digest in INPUTS]
    a,b,c=[read(q,digest) for q,(name,digest) in zip(raw,INPUTS)]
    if tamper:
        for q,(name,digest) in zip(raw,INPUTS):
            negative(q,digest)
    out=[test(False,b,a,verbose),test(True,c,a,verbose)]
    for q,(name,digest) in zip(raw,INPUTS):
        check((ROOT/name).read_bytes()==q,"source changed")
    return dict(sources=[list(t) for t in INPUTS],results=out)


def mutate(c):
    raw=json.dumps(c)
    for name in ("duplicate","decimal","boolean","nan","omit","digest","index","value","portable","total"):
        q=json.loads(raw)
        if name=="duplicate":bad='{"results":[],'+raw[1:]
        elif name in ("decimal","boolean","nan"):bad='{"extra":'+{"decimal":"1.0","boolean":"true","nan":"NaN"}[name]+','+raw[1:]
        else:
            r=q["results"][0]
            if name=="omit":r["failures"].pop()
            if name=="digest":q["sources"][1][1]="bad"
            if name=="index":r["failures"][2][0]+=1
            if name=="value":r["failures"][1][-1][-1][0]^=1
            if name=="portable":r["sample"][0][1]+=1
            if name=="total":r["totals"][0]-=1
            bad=json.dumps(q)
        check(raw!=bad,"mutation")
        try:verify(bad,c)
        except ValueError:print("REJECT supplement",name)
        else:raise RuntimeError(name)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    for flag in ("generate","tamper","verbose"):cli.add_argument("--"+flag,action="store_true")
    args=cli.parse_args()
    out=run(args.tamper,args.verbose)
    dest=ROOT/"affine_replay.json"
    if args.generate:dest.write_text(json.dumps(out,separators=(",",":"))+"\n")
    verify(dest.read_text(),out)
    for r in out["results"]:
        print("mode",r["mode"],"sample",len(r["sample"]),"physical",len(r["failures"]),r["histogram"])
    if args.tamper:mutate(out)
    print("VERIFIED portable sample and 610 direct replays")
