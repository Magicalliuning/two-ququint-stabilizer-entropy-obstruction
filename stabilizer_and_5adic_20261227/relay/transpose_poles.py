#!/usr/bin/env python3
"""Endpoint and diagonal covers for the transpose with negation.

The endpoint masks and the pure-diagonal classes are computed separately.
There is no need to assume a common orbit representative for the two.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations,product
from pathlib import Path
import argparse
import json
from local3 import I,LINES,MUL,total,check,field_checks
from negation3 import (G,OPP,REPS,add,bits,positions,times,allowed_ends)
from negation_lift import representatives
from pole3 import verify

ROOT=Path(__file__).resolve().parent


def action(a,b,c,d):
    return [((a*(s//5)+b*s)%5)*5+(c*(s//5)+d*s)%5 for s in G]


def endpoint_classes():
    gens=[action(2,0,0,1),action(0,1,1,0),action(1,0,1,1)]
    seen=set()
    out=[]
    for word in product(range(3),repeat=12):
        t=bits(i if j==1 else OPP[i] for i,j in zip(REPS,word) if j)
        if not t or t in seen:
            continue
        todo=[t]
        seen.add(t)
        for a in todo:
            ids=positions(a)
            for m in gens:
                v=bits(m[j] for j in ids)
                if v not in seen:
                    seen.add(v)
                    todo.append(v)
        out.append((positions(t),len(todo)))
    check(len(seen)==sum(n for p,n in out)==3**12-1 and len(out)==1171,"endpoint cover")
    return out


BASIS={d:[add(times(1 if d>=5 else 5,i//5),times(d,i%5)) for i in G] for d in REPS}


def normal(d,X):
    return tuple(i for i,v in enumerate(BASIS[d]) if v in X)


@lru_cache(None)
def narrow(E):
    # At horizontal frequency 1 suppose at most two vertical frequencies
    # are nonzero. Cubing populates each entire projective frequency line.
    if len(set(i//5 for i in E))<4:
        return False
    for forbid in combinations(I,3):
        Z=[times(5*x+1,k) for x in forbid for k in range(1,5)]
        n,w=allowed_ends(E,Z)
        if w==bits(E):
            return True
    return False


def axial(A):
    # Each occupied row must have a nonzero index, and no two of the
    # occupied indices can be opposite. Each has four or five points.
    for a,b in LINES:
        n=Counter((a*(x//5)+b*x)%5 for x in A)
        if all(i and -i%5 not in n and v>=4 for i,v in n.items()):
            return [a,b,sorted([i,v] for i,v in n.items())]
    raise ValueError("no parallel cover")


def endpoints():
    rows=[]
    stat=Counter()
    for A,n in endpoint_classes():
        f=[tuple(i for i in A if OPP[add(i,d)] in A) for d in G]
        check(not f[0],"pole on diagonal")
        one=next((d for d in G if len(f[d])==1),None)
        if one is not None:
            stat["singleton"]+=1
            rows.append([A,n,1,one])
            continue
        for d in REPS:
            u,v=f[d],f[OPP[d]]
            if not u or not v:
                continue
            if not narrow(normal(d,u)) and not narrow(normal(d,v)):
                stat["broad"]+=1
                rows.append([A,n,2,d])
                break
        else:
            reason=axial(A)
            stat["parallel"]+=1
            rows.append([A,n,3,reason])
    return dict(count=dict(stat),survivors=[r for r in rows if r[2]==3],cases=rows)


def rotate(p,a,b):
    c,d=(0,1) if a else (1,0)
    return bytes(p[5*((i*c+s*a)%5)+(i*d+s*b)%5] for i in I for s in I)


def row_test(p,i):
    v=[]
    for t in I:
        c=total(MUL[p[5*i+s]][p[5*(-i%5)+(s+t)%5]] for s in I)
        if c not in (1,2):
            return None
        if c==2 and any(p[5*j+s] and p[5*((j-2*i)%5)+(s+t)%5] for j in I for s in I if j!=i):
            return None
        v.append(c)
    check(len(set(v))==1,"nonconstant row profile")
    j=(2*i)%5
    size=sum(bool(p[5*j+s]) for s in I)
    check((v[0]==1 and size>0) or (v[0]==2 and size==0),"unused row")
    return [i,v[0],size]


def diagonals():
    data=representatives()
    out=[]
    size=Counter()
    for ix,(p,m) in enumerate(data):
        v=min(sum(bool(p[i] and p[add(i,d)]) for i in G) for d in REPS)
        size[v]+=1
        check(v>=3,"too few diagonal products")
        for j,(a,b) in enumerate(LINES):
            r=rotate(p,a,b)
            passed=[h for i in (1,2) if (h:=row_test(r,i)) is not None]
            check(len(passed)<=1,"two mirrors")
            if passed:
                out.append([ix,j,list(r)]+passed[0])
    counts=Counter(x[-2] for x in out)
    check(len(out)==125 and counts=={1:121,2:4},"mirror count")
    return dict(minima=sorted([s,m] for s,m in size.items()),profiles=out,
                constant_one=counts[1],constant_two=counts[2])


def compute():
    field_checks()
    check(all(sorted(t)==list(G) and t[1]==d for d,t in BASIS.items()),"step basis")
    a=endpoints()
    check([len(z[0]) for z in a["survivors"]]==[4,5,9,10],"endpoint shapes")
    return dict(endpoints=a,diagonal=diagonals())


def controls(c):
    raw=json.dumps(c)
    for key in ("duplicate","float","nan","bool","singleton","cover","terminal","weight",
                "class","diagonal","unused","profile","occurrence","omit"):
        q=json.loads(raw)
        if key=="duplicate":
            bad='{"endpoints":{},'+raw[1:]
        elif key in ("float","nan","bool"):
            bad=raw.replace('"constant_two": 4','"constant_two": '+{"float":"4.0","bool":"true","nan":"NaN"}[key],1)
        else:
            e,d=q["endpoints"],q["diagonal"]
            if key=="singleton":e["count"]["singleton"]+=1
            if key=="cover":e["survivors"][0][3][-1][0][1]-=1
            if key=="terminal":e["cases"][-1][2]^=1
            if key=="weight":e["cases"][0][1]+=1
            if key=="class":e["survivors"].pop()
            if key=="diagonal":d["profiles"][0][2][0]^=1
            if key=="unused":d["profiles"][-1][-1]+=1
            if key=="profile":d["profiles"][0][-2]^=1
            if key=="occurrence":d["minima"][0][0]-=1
            if key=="omit":d["profiles"].pop()
            bad=json.dumps(q)
        check(raw!=bad,"tamper test setup")
        try:
            verify(bad,c)
        except ValueError as err:
            print("REJECT",key,err)
        else:
            raise RuntimeError(key)
    check(narrow((0,5,10,15,20)) and not narrow((0,5,10)),"narrow controls")
    try:
        axial([0])
    except ValueError:
        print("CONTROL complete line, three-row rejection, and missing axial cover")
    else:
        raise RuntimeError("axial test")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    dest=ROOT/"transpose_poles.json"
    result=compute()
    if args.generate:
        dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
    verify(dest.read_text(),result)
    e,d=result["endpoints"],result["diagonal"]
    print("endpoints",e["count"],"parallel sizes",[len(z[0]) for z in e["survivors"]])
    print("minimum pairs",d["minima"])
    print("mirror correlations one, two",d["constant_one"],d["constant_two"])
    if args.tamper:
        controls(result)
    print("VERIFIED transpose-negation pole geometry")
