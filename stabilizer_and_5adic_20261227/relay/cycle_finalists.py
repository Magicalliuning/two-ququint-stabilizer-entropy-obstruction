#!/usr/bin/env python3
"""Reconstruct each first-step survivor over F(3^20) in physical coordinates.

This supplement reads the row indices selected by the big certificates;
it replays only their portable joins. The paired products are then
evaluated from the original rank-one factors, with no normal-basis
Fourier cancellation and no exponent-based frequency tests.
"""
from collections import defaultdict
from pathlib import Path
from itertools import product
import argparse
import json
from cycle_reflection import (Tables,Field,catalog,center,join,plain_profiles,
                              trans_profiles,ORDER,COUNT,check,field_checks)
from cycle3 import D,amp
from local3 import ADD,MUL,W,NEG,ETA,I,total,DIGITS,power
from pole3 import verify,strict_pairs,reject


def no_bool(obj,path="$"):
    if isinstance(obj,bool):
        raise ValueError(f"bool forbidden at {path}")
    if isinstance(obj,dict):
        for k,v in obj.items():
            no_bool(v,f"{path}.{k}")
    elif isinstance(obj,list):
        for i,v in enumerate(obj):
            no_bool(v,f"{path}[{i}]")


def load_strict_json(raw):
    data=json.loads(raw,object_pairs_hook=strict_pairs,parse_float=reject,parse_constant=reject)
    no_bool(data)
    return data

ROOT=Path(__file__).resolve().parent
ZERO=bytes(5)
ONE=bytes([1,0,0,0,0])
TWO=bytes([2,0,0,0,0])


def add(a,b):
    return bytes(ADD[x][y] for x,y in zip(a,b))


def times(a,b):
    # The degree-five polynomial is Z^5 + 2Z^4 + 1 over F81.
    r=[0]*9
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            r[i+j]=ADD[r[i+j]][MUL[u][v]]
    for t in range(8,4,-1):
        r[t-1]=ADD[r[t-1]][r[t]]
        r[t-5]=ADD[r[t-5]][NEG[r[t]]]
    return bytes(r[:5])


def emit(a):
    u,v=a
    return bytes(ADD[(u//3**i)%3][MUL[ETA][(v//3**i)%3]] for i in I)


def power20(a,e):
    r=ONE
    while e:
        if e%2:
            r=times(r,a)
        a=times(a,a)
        e//=2
    return r


def raw_block(x,y):
    a,b=emit(x),emit(y)
    u=[a]
    v=[b]
    for _ in range(4):
        u.append(power20(u[-1],729))
        v.append(power20(v[-1],729))
    check(power20(u[-1],729)==a and power20(v[-1],729)==b,"cycles")
    return [times(s,t) for s in u for t in v]


def readings(rows):
    z={}
    for d,t,k in product(I,repeat=3):
        y=ZERO
        for i,s in product(I,repeat=2):
            q=rows[i][5*s+(s+d)%5]
            a=MUL[W[(i*t+k*(s+3*d))%5]]
            y=add(y,bytes(a[v] for v in q))
        z[d,t,k]=y
    check(z[0,0,0]==ONE,"total trace")
    failures=[]
    for d in (0,1,2):
        for t,k in product(I,repeat=2):
            if not (d or t or k):
                continue
            h=z[d,t,k]
            j=z[-d%5,-t%5,-k%5]
            v=times(h,j)
            if v!=TWO:
                failures.append([d,t,k,list(h),list(j),list(v)])
    return failures


def factors(T,p,slot,rec):
    e=T.index[p]
    if e<0:
        return (0,0),(0,0)
    B=T.B
    if slot:
        loc=(rec[6]-e,rec[7]-e)
        possible=[j for j,angles in enumerate(T.deltas) if angles[2:]==loc]
        check(len(possible)==1,"free-row line")
    else:
        possible=range(COUNT)
    pair=[]
    for j in possible:
        x=T.exps[(e+j)%ORDER]
        y=T.exps[-j%ORDER]
        if not slot:
            q=[B.norm9(B.product9(x,B.tau(y,d))) for d in D]
            if T.trans:
                if B.product9(x,(x[0],B.neg[x[1]]))==(0,0):
                    continue
                if not any(y==(B.mul[c][x[0]],B.neg[B.mul[c][x[1]]]) for c in (1,2)):
                    continue
                f=tuple(amp(q[i],D[i],k) for i in (0,2) for k in (1,2))
            else:
                # For the ordinary centre the products, not necessarily
                # the individual factors, must be in the degree-five field.
                if any(not set(v)<={0,1,2} for v in q):
                    continue
                f=tuple(amp(v,d,1) for v,d in zip(q,D))
            if f!=rec:
                continue
        pair.append((x,y))
    check(len(pair)>0,"central factor recovery")
    if slot:
        return pair[0]
    return pair


def check_factorization(T,p,rec,cache):
    B=T.B
    trans=T.trans
    q,r=rec[1:]
    a=factors(T,p[5:10],1,q)
    b=factors(T,p[10:15],2,r)
    def dual(pair):
        u,v=pair
        return ((v[0],B.neg[v[1]]),(u[0],B.neg[u[1]])) if trans else (
                (u[0],B.neg[u[1]]),(v[0],B.neg[v[1]]))
    middle=(p[:5],rec[0])
    if middle not in cache:
        cache[middle]=factors(T,p[:5],0,rec[0]) if any(p[:5]) else [((0,0),(0,0))]
    hits=[]
    for z in cache[middle]:
        pairs=[z,a,b,dual(b),dual(a)]
        check(all(B.norm9(B.product9(x,y))==p[i*5:i*5+5] for i,(x,y) in enumerate(pairs)),
              "original diagonal")
        rows=[raw_block(x,y) for x,y in pairs]
        for i,s,t in product(I,repeat=3):
            c=rows[i][5*s+t]
            l,r0=(t,s) if trans else (s,t)
            check(power20(c,3)==rows[-i%5][5*((l+1)%5)+(r0+1)%5],"original Frobenius form")
        bad=readings(rows)
        if any(d!=2 or k==0 for d,t,k,*_ in bad):
            continue
        check(len(bad)>0,"unexpected survivor")
        hits.append([[[list(x),list(y)] for x,y in pairs],bad])
    check(len(hits)==1,"unique factor tuple")
    return hits[0]


def recover(trans):
    B=Field()
    check(B.p==(1,0,0,0,2,1),"polynomial")
    T=Tables(B,trans)
    data=load_strict_json((ROOT/("cycle_reflection_transpose.json" if trans else "cycle_reflection.json")).read_text())
    opts=trans_profiles() if trans else plain_profiles()
    central=catalog(B,trans)
    out=[]
    cache={}
    for i,(p,mass,n,found) in enumerate(data["rows"]):
        if not n[6]:
            continue
        p=bytes(p)
        a=T.build(T.index[p[5:10]])
        b=T.build(T.index[p[10:15]])
        captures=[]
        def hold(f,g,h):
            captures.append((f,g,h))
            return False
        T.last=hold
        counts,_=join(T,center(central[p[:5]],opts,T.twin),a,b)
        check(n==counts and n[6]==len(captures),"first-stage join")
        for rec in captures:
            v,bad=check_factorization(T,p,rec,cache)
            out.append([i,v,bad])
    check(len(out)==data["total"][6]==(4 if trans else 8),"full list")
    return out


def tamper(q):
    raw=json.dumps(q)
    for key in ("duplicate","decimal","bool","nan","index","vector","rhs","direction","omit"):
        a=json.loads(raw)
        if key=="duplicate":
            bad='{"ordinary":[],'+raw[1:]
        elif key in ("decimal","bool","nan"):
            bad=raw.replace('"count": 12','"count": '+{"decimal":"12.0","bool":"true","nan":"NaN"}[key],1)
        else:
            if key=="index":a["ordinary"][0][0]+=1
            if key=="vector":a["transpose"][0][1][1][0][0]^=1
            if key=="rhs":a["ordinary"][0][2][0][-1]=list(TWO)
            if key=="direction":a["transpose"][0][2][0][0]=1
            if key=="omit":a["ordinary"].pop()
            bad=json.dumps(a)
        check(bad!=raw,"tamper setup")
        try:
            verify(bad,q)
        except ValueError as err:
            print("REJECT",key,err)
        else:
            raise RuntimeError(key)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    field_checks()
    check(power20(emit((3,0)),3**5)==emit((3,0)),"degree five")
    dest=ROOT/"cycle_finalists.json"
    result=dict(count=12,ordinary=recover(False),transpose=recover(True))
    if args.generate:
        dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
    verify(dest.read_text(),result)
    for k in ("ordinary","transpose"):
        print(k,[(i,len(b),b[0][-1]) for i,v,b in result[k]])
    if args.tamper:
        tamper(result)
    print("VERIFIED 12 first-step lifts directly over the degree twenty field")
