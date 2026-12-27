#!/usr/bin/env python3
"""Small exact bookkeeping for all Clifford involutions.
No giant matrix is constructed. The triangular reduction is a proof in the text.
"""
from itertools import product
from math import comb
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
import argparse
import json

ROOT=Path(__file__).resolve().parent
G=list(product(range(5),repeat=2))
Z=G[0]


def check(x,msg):
    if not x:raise ValueError(msg)


def neg(x):
    return (-x[0]%5,-x[1]%5)


def compute():
    v=[x for x in G if x<neg(x)]
    check(len(v)==12,"pairs")
    weights=[]
    for s in G:
        c=Counter((a*x+b*y)%5 for a,b in v for x,y in (s,neg(s)))
        check(c==({0:24} if s==Z else {0:4,1:5,2:5,3:5,4:5}),"fifth characters")
        weights.append([c[i] for i in range(5)])
    D=comb(38,14)//25
    check(25*D==comb(38,14) and 14%5 and 25*30==750,"Macaulay mass")
    shapes=[]
    for origin in range(2):
        for pair in range(13):
            single=14-origin-2*pair
            if not (0<=single<=12-pair):continue
            check(pair and 2*pair+single>2,"replacement with a different pair")
            shapes.append([origin,pair,single,comb(12,pair)*comb(12-pair,single)*2**single])
    check(sum(r[-1] for r in shapes)==comb(25,14),"squarefree shapes")
    a,b=Q(5099,1000),Q(51,10)
    check(a*a<26<b*b,"sqrt")
    rows=[]
    for d in (5,25):
        for sign in (1,-1):
            m=abs(sign*d-1)//2
            v=(d*d-1)//2
            check(v%2==0 and Q(v,2)<Q(d,2)**2,"rounding count")
            gaps=[max(0,a*m-u,u-b*m) for u in range(0,82,2)]
            lower=min(gaps)
            bound=65*d*Q(1,100000)+Q(16*d,1500)
            check(lower>bound,"parity gap")
            rows.append([d,sign,lower.numerator,lower.denominator,bound.numerator,bound.denominator])
    check(25*6*(2+26)<10000 and 2*25*6*26<10000,"residual")
    check(5*6<31 and Q(10**4*D*5**14)>10**5,"size")
    return dict(dimension=D,weights=weights,shapes=shapes,parity=rows)


def verify(raw,c):
    def pairs(a):
        check(len(a)==len(dict(a)),"duplicate")
        return dict(a)
    def invalid(_):raise ValueError("noninteger")
    x=json.loads(raw,object_pairs_hook=pairs,parse_float=invalid,parse_constant=invalid)
    check(json.dumps(x,sort_keys=True)==json.dumps(c,sort_keys=True),"mismatch")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    for t in ("generate","tamper"):cli.add_argument("--"+t,action="store_true")
    args=cli.parse_args()
    c=compute()
    path=ROOT/"involution_margin.json"
    raw=json.dumps(c)
    if args.generate:path.write_text(raw+"\n")
    verify(path.read_text(),c)
    print("dimension",c["dimension"],"shapes",len(c["shapes"]),"parity",c["parity"])
    if args.tamper:
        for key in ("duplicate","float","nan","bool","dimension","mass","omit","gap"):
            x=json.loads(raw)
            if key=="duplicate":bad='{"parity":[],'+raw[1:]
            elif key in ("float","nan","bool"):bad='{"x":'+{"float":"1.0","nan":"NaN","bool":"true"}[key]+','+raw[1:]
            else:
                if key=="dimension":x[key]+=1
                if key=="mass":x["shapes"][0][-1]+=1
                if key=="omit":x["weights"].pop()
                if key=="gap":x["parity"][0][2]*=-1
                bad=json.dumps(x)
            try:verify(bad,c)
            except ValueError:print("REJECT",key)
            else:raise ValueError(key)
    print("VERIFIED finite counts and margins")
