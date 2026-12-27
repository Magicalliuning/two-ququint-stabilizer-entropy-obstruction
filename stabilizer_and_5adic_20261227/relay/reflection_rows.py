#!/usr/bin/env python3
"""Finite linear algebra for the one-coordinate reflection at three.

Use the two minority row counts after affine reindexing of five rows.
The no-minority case does not require elimination.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import argparse
import json
from local3 import ADD,MUL,W,I,total,power,check,field_checks
from pole3 import verify
from negation3 import OPP,allowed_ends,bits,positions
from negation_lift import MARKS,CUBE

ROOT=Path(__file__).resolve().parent


def forbidden():
    # For each k=1 frequency (t,1), its opposite partner under the
    # twist lands at (2t,3). Both signs of one of these must vanish.
    for z in product((0,1),repeat=6):
        p=5*(1+z[0])
        rows=[0,p,OPP[p]]
        for i,choice in enumerate(z[1:]):
            v=5*((2*i)%5)+3 if choice else 5*i+1
            rows.extend((v,OPP[v]))
        check(len(set(rows))==13,"thirteen constraints")
        yield sorted(rows)


def orientations():
    patterns=set()
    for a,b,c in product((0,1,2),repeat=3):
        color=a,b,c,c,b
        r=bits(x for x in I if color[x]==1 and color[(x+1)%5]==2)
        patterns.add(r)
    full=sorted(v for v in patterns if not any(v!=w and (v&w)==v for w in patterns))
    check(full==[9,18],"two orientations")
    freq=list(forbidden())
    check(len(set(map(tuple,freq)))==64,"frequency patterns")
    table=[]
    dims=[]
    for m in (1,2):
        time=sum((9 if i<m else 18)<<(5*i) for i in I)
        mini=(1<<(5*m))-1
        trials=[]
        for rows in freq:
            n,mask=allowed_ends(positions(time),rows)
            check((mask&mini)==0,"mixed support")
            check((mask&time)==mask and bool(mask)==bool(n),"kernel support")
            trials.append([n,mask])
        d=Counter(k for k,v in trials)
        dims.append(sorted([k,u] for k,u in d.items()))
        table.append([m,time,trials])
    return dict(patterns=sorted(patterns),frequency=freq,kernels=table,dimensions=dims)


def choices():
    sets=[{x for x in I if (b>>x)&1} for b in range(1,32)]
    symmetric=[a for a in sets if a=={-s%5 for s in a}]
    out=[]
    for x,y in product(symmetric,repeat=2):
        if not x.isdisjoint(y):
            continue
        single=[]
        for d in range(1,5):
            pair=[a for a in sorted(x) if (a+d)%5 in y]
            if len(pair)==1:
                single.append([d,pair[0],(pair[0]+d)%5])
        check(single,"unique column pair")
        out.append([sorted(x),sorted(y),single])
    check(len(out)==12,"ordered sets")
    return out


def traces():
    # Explicitly generate the length-five horizontal marginal by Fourier
    # inversion. Recheck directly the trace, twist, and paired readings.
    out=[]
    pairs=sorted([a,b] for a in I for b in I if a<b and (a+b)%5)
    for line in MARKS:
        T=bytes(MUL[2][ADD[1][q]] for q in line)
        check(total(T)==1 and all(T[-x%5]==CUBE[T[x]] for x in I),"trace twist")
        H=[total(MUL[z][W[k*i%5]] for i,z in enumerate(T)) for k in I]
        check(all(MUL[H[k]][H[-k%5]]==2 for k in range(1,5)),"trace pairing")
        prod=[MUL[T[a]][T[b]] for a,b in pairs]
        check(1 not in prod,"forbidden product")
        out.append([list(T),H,prod])
    check(len(set(tuple(t) for t,h,q in out))==10,"trace choices")
    return dict(pairs=pairs,values=out)


def compute():
    field_checks()
    return dict(orientation=orientations(),column=choices(),trace=traces())


def controls(c):
    raw=json.dumps(c)
    for key in ("duplicate","float","nan","bool","patterns","rank","kernel","omit","freq",
                "choices","pair","trace","product"):
        q=json.loads(raw)
        if key=="duplicate":
            bad='{"trace":{},'+raw[1:]
        elif key in ("float","nan","bool"):
            bad=raw.replace('"patterns": [0','"patterns": ['+{"float":"0.0","nan":"NaN","bool":"false"}[key],1)
        else:
            v=q["orientation"]
            if key=="patterns":v["patterns"].pop()
            if key=="rank":v["kernels"][1][2][0][0]+=1
            if key=="kernel":v["kernels"][0][2][1][1]^=1
            if key=="omit":v["kernels"][0][2].pop()
            if key=="freq":v["frequency"][0].reverse()
            if key=="choices":q["column"].pop()
            if key=="pair":q["column"][1][2][0][0]=0
            if key=="trace":q["trace"]["values"][1][0][0]^=1
            if key=="product":q["trace"]["values"][-1][2][0]=1
            bad=json.dumps(q)
        check(bad!=raw,"tamper setup")
        try:
            verify(bad,c)
        except ValueError as err:
            print("REJECT",key,err)
        else:
            raise RuntimeError(key)
    check(allowed_ends([0,1],[0])==(1,3),"dependent columns")
    check(allowed_ends([0,1],[0,1])==(0,0),"independent columns")
    print("CONTROL two Fourier pairs with different ranks")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    dest=ROOT/"reflection_rows.json"
    result=compute()
    if args.generate:
        dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
    verify(dest.read_text(),result)
    print("row patterns",result["orientation"]["patterns"],"nullities",result["orientation"]["dimensions"])
    print("ordered column sets",len(result["column"]),"marginals",len(result["trace"]["values"]),
          "products",len(result["trace"]["pairs"]))
    if args.tamper:
        controls(result)
    print("VERIFIED reflection twist, row supports and marginals")
