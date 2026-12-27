#!/usr/bin/env python3
"""Finite incidence, Fourier and rational margin checks for the antiunitary bound."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from pathlib import Path
import json
import argparse
from pole3 import verify
from local3 import check

ROOT=Path(__file__).resolve().parent
V=list(product(range(5),repeat=4))
O=V[0]
A=range(1,5)


def scale(k,x):
    return tuple((k*t)%5 for t in x)


def pair(x,y):
    return (x[2]*y[0]+x[3]*y[1]-x[0]*y[2]-x[1]*y[3])%5


def incidence():
    lines=sorted({min(scale(k,x) for k in A) for x in V[1:]})
    check(len(lines)==156,"projective mass")
    inc=[]
    rows=[]
    for i,x in enumerate(lines):
        neighbors=[]
        coeff=[]
        for j,y in enumerate(lines):
            block=[pair(scale(k,y),x)*3%5 for k in A]
            h=Counter(block)
            check(len({h[u] for u in A})==1,"character trace rational")
            c=h[0]-h[1]
            check(c==(4 if not pair(y,x) else -1),"averaged row")
            coeff.append(c-25*int(i==j))
            if c==4:neighbors.append(j)
        check(i in neighbors and len(neighbors)==31,"point plane")
        check(Counter(coeff)=={-21:1,4:30,-1:125},"raw coefficients")
        coeff=[z+1 for z in coeff]
        check(Counter(coeff)=={-20:1,5:30,0:125},"centered coefficients")
        check(all(c%5==0 for c in coeff) and sum(coeff)%10==0,"integer sign parity")
        inc.append(neighbors)
        rows.append(coeff)
    check(all(rows[i][j]==rows[j][i] for i,j in product(range(156),repeat=2)),"symmetric")
    check(all(len(set(x)&set(y))==(31 if i==j else 6)
              for i,x in enumerate(inc) for j,y in enumerate(inc)),"design")
    return inc


def margins():
    d=F(38,39)
    r=F(13,500)
    a=F(5099,1000)
    b=F(51,10)
    base=F(150,156)*F(650,4)*(1-d)
    slope=F(150,156)*650-F(235,156)*F(25,4)*65
    out=[26-a*a,b*b-26,d-(1-r/2)**2,
         F(25,4)**2-F(156,4),slope,
         30-5*b-base,F(25,4)*a-25,
         (5-F(25,4)*r)*a-20-base-25*r,
         150//2-20,F(150,1)-85]
    check(all(t>0 for t in out),"strict margins")
    check(26**2*25//4==65**2 and 26*25-26==4*156,"normalizations")
    check(30*5==150 and 170==2*85 and 150+85==235,"column costs")
    check((1-d)/2==F(1,78) and ((1-d)/4)**2==F(1,24336),"corollaries")
    return [[s.numerator,s.denominator] for s in (base,*out)]


def compute():
    return dict(perpendicular=incidence(),bounds=margins(),normalizations=[156,31,30,125,25,26])


def tamper(c):
    raw=json.dumps(c)
    for key in ("duplicate","decimal","nan","bool","neighbor","margin","omit","mass"):
        a=json.loads(raw)
        if key=="duplicate":bad='{"bounds":[],'+raw[1:]
        elif key in ("decimal","nan","bool"):bad='{"x":'+{"decimal":"1.0","nan":"NaN","bool":"true"}[key]+','+raw[1:]
        else:
            if key=="neighbor":a["perpendicular"][0][0]^=1
            if key=="margin":a["bounds"][-2][0]*=-1
            if key=="omit":a["perpendicular"].pop()
            if key=="mass":a["normalizations"][0]+=1
            bad=json.dumps(a)
        try:verify(bad,c)
        except ValueError:print("REJECT",key)
        else:raise ValueError("accepted "+key)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    for tag in ("generate","tamper"):cli.add_argument("--"+tag,action="store_true")
    args=cli.parse_args()
    c=compute()
    path=ROOT/"projective_rounding.json"
    if args.generate:path.write_text(json.dumps(c,separators=(",",":"))+"\n")
    verify(path.read_text(),c)
    print("projective rows",len(c["perpendicular"]),"weights",c["normalizations"])
    print("base and strict margins",c["bounds"])
    if args.tamper:tamper(c)
    print("VERIFIED projective incidence and rational margins")
