#!/usr/bin/env python3
"""Small support proof for a transposed inertia involution at three.
Check the 80 nonempty, opposite-disjoint unions of three-cycles.
"""
from itertools import product
from collections import Counter
from pathlib import Path
from pole3 import verify
from local3 import check,W,ADD,MUL
import argparse
import json

ROOT=Path(__file__).resolve().parent
G=list(product(range(5),repeat=2))


def neg(a):
    return tuple(-i%5 for i in a)


def add(a,b):
    return tuple((i+j)%5 for i,j in zip(a,b))


def T(a):
    return (-a[1])%5,(a[0]-a[1])%5


def axis(A):
    return any(len({(x*i+y*j)%5 for i,j in A})==1 for x,y in G[1:])


def witness(S):
    pairs={a:[s for s in sorted(S) if add(a,neg(s)) in S] for a in G}
    for a in sorted(S):
        if len(pairs[neg(a)])<=2:
            check(pairs[neg(a)] and add(T(a),T(T(a)))==neg(a),"own orbit")
            return [1,list(a),len(pairs[neg(a)])]
    for a in G[1:]:
        if 0<len(pairs[a])<=2 and pairs[neg(a)]:
            return [2,list(a),len(pairs[a]),len(pairs[neg(a)])]
    for a in G[1:]:
        if len(pairs[a])==4 and len(pairs[neg(a)])==5 and not axis(pairs[neg(a)]):
            return [3,list(a),[list(t) for t in pairs[a]],[list(t) for t in pairs[neg(a)]]]
    raise ValueError("uncovered")


def compute():
    cyclic=[]
    for a in G[1:]:
        if all(a not in s and neg(a) not in s for s in cyclic):cyclic.append({a,T(a),T(T(a))})
    check(len(cyclic)==4 and all(len(t)==3 for t in cyclic),"four pairs")
    rows=[]
    for v in product((0,1,2),repeat=4):
        if not any(v):continue
        S=set().union(*(set() if x==0 else o if x==1 else set(map(neg,o)) for o,x in zip(cyclic,v)))
        check(len(S)==3*sum(x!=0 for x in v) and not (S&set(map(neg,S))),"disjoint")
        rows.append([list(v),len(S),witness(S)])
    cos=[ADD[W[j]][W[-j%5]] for j in range(3)]
    check(all(cos) and len({MUL[x][x] for x in cos})==3,"nonzero distinct up to sign")
    return dict(orbits=[[list(v) for v in sorted(t)] for t in cyclic],cosines=cos,rows=rows,
                totals=sorted([a,b,c] for (a,b),c in Counter((x,w[0]) for v,x,w in rows).items()))


def tamper(c):
    raw=json.dumps(c)
    for key in ("duplicate","float","nan","bool","orbit","cosine","witness","mass","omit"):
        q=json.loads(raw)
        if key=="duplicate":bad='{"rows":[],'+raw[1:]
        elif key in ("float","nan","bool"):bad='{"x":'+{"float":"1.0","nan":"NaN","bool":"true"}[key]+','+raw[1:]
        else:
            if key=="orbit":q["orbits"][0][0][0]^=1
            if key=="cosine":q["cosines"][1]^=1
            if key=="witness":q["rows"][1][2][0]^=1
            if key=="mass":q["totals"][-1][2]+=1
            if key=="omit":q["rows"].pop()
            bad=json.dumps(q)
        check(raw!=bad,"mutation")
        try:verify(bad,c)
        except ValueError:print("REJECT",key)
        else:raise RuntimeError(key)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    q=compute()
    path=ROOT/"tame_pole.json"
    if args.generate:path.write_text(json.dumps(q,separators=(",",":"))+"\n")
    verify(path.read_text(),q)
    print("totals",q["totals"],"cosines",q["cosines"])
    if args.tamper:tamper(q)
    print("VERIFIED 80 possibilities")
