#!/usr/bin/env python3
"""Independent integer monomial lists for the two traces, plus Q(sqrt(30)).
This is a symbolic check of identities and constant comparisons, not a
formal proof of the analytic projection bound.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import json
from pole3 import verify
ROOT=Path(__file__).resolve().parent
G=tuple(product(range(5),repeat=2))


def require(v,msg):
    if not v:
        raise ValueError(msg)


def lin(*args):
    return tuple(sum(c*x[j] for c,x in args)%5 for j in (0,1))


def c(s,t):
    return lin((2,s),(1,t)),lin((1,s),(2,t))


def trace_tags():
    # Keep ordered X and Y slots, and the whole linear frequency tag
    # before specializing the five roots. This is stronger than
    # identifying repeated monomials by commutativity.
    rows=[]
    for u in G:
        direct1=Counter()
        target1=Counter()
        direct2=Counter()
        target2=Counter()
        for s in G:
            end=lin((1,s),(1,u))
            mid=lin((1,s),(3,u))
            direct1[(*c(s,end),mid)]+=1
            target1[(s,end,lin((2,mid),))]+=1
            for t in G:
                x,y=c(s,t)
                z,w=c(t,end)
                direct2[(x,w,z,y,mid)]+=1
                # H_(2u,-v) H_(-u,-2v), independent summation starts s,t.
                a=lin((1,s),(2,u))
                b=lin((1,t),(-1,u))
                tag=lin((-1,s),(-1,u),(-2,t),(1,u))
                target2[(s,a,t,b,tag)]+=1
        require(direct1==target1 and direct2==target2,"Weyl monomial identity")
        rows.append([list(u),len(direct1),len(direct2)])
    require(len(set(c(s,t) for s,t in product(G,repeat=2)))==625,
            "matrix permutation")
    return rows


class Q:
    def __init__(self,x,y=0):
        self.x=F(x)
        self.y=F(y)
    def __add__(self,v):
        if not isinstance(v,Q):v=Q(v)
        return Q(self.x+v.x,self.y+v.y)
    __radd__=__add__
    def __mul__(self,v):
        if not isinstance(v,Q):v=Q(v)
        return Q(self.x*v.x+30*self.y*v.y,self.x*v.y+self.y*v.x)
    __rmul__=__mul__
    def __neg__(self):
        return Q(-self.x,-self.y)
    def __sub__(self,v):
        return self+(-v)
    def __rsub__(self,v):
        return (-self)+v
    def __pow__(self,n):
        a=Q(1)
        for _ in range(n):
            a=a*self
        return a
    def sign(self):
        x,y=self.x,self.y
        if not y:return (x>0)-(x<0)
        if y<0:return -(-self).sign()
        if x>=0:return 1
        return (30*y*y>x*x)-(30*y*y<x*x)
    def pack(self):
        return [self.x.numerator,self.x.denominator,self.y.numerator,self.y.denominator]


def constants():
    r=Q(F(1,13),F(1,26))
    s=Q(F(-1,13),F(4,65))
    q=8*r**4+5*s**4
    a=2*(r*r-r*s+s*s)
    b=4*r*s*(r-s)
    for x in (8*r-5*s-1,8*r*r+5*s*s-1,q-Q(F(1247,10985),F(-72,10985)),
              4*r**3-2*a*r-b,-4*s**3+2*a*s-b):
        require(x.sign()==0,"spectral identity")
    for v in (q-F(97,1250),F(49,625)-q,r-F(287,1000),F(288,1000)-r,
              s-F(260,1000),F(261,1000)-s,a,F(4,25)-a,b,F(17,2000)-b,
              3*r*r-a,3*s*s-a):
        require(v.sign()==1,"positive quadratic irrational")
    delta=F(49,625)-F(1,13)+F(2,2500*13)
    require(delta==F(1,650),"squared head bound")
    gaps=[
        F(1,25)**2-delta,F(1,13)-F(1,25)-F(19,100)**2,
        F(1,13)-F(27,100)**2,F(7,100)**2-F(12,2500),
        F(142,1000)**2-13*delta,
        F(38,100)-F(7,100)-F(142,460),
        F(25,13)-F(138,100)**2,
        F(97,1250)-F(4,25*2500)-F(17,2000)*F(7,100)-F(1,13)-F(1,60000)]
    require(min(gaps)>0,"rational strict margins")
    return [v.pack() for v in (r,s,a,b,q)],[[v.numerator,v.denominator] for v in gaps]


def compute():
    q,m=constants()
    rows=trace_tags()
    return dict(basis=[1,30],quadratic=q,margins=m,rows=rows,
                totals=[sum(r[i] for r in rows) for i in (1,2)])


def tamper(c):
    raw=json.dumps(c)
    for name in ("duplicate","float","bool","nan","identity","omit","margin","radical"):
        a=json.loads(raw)
        if name=="duplicate":
            bad='{"rows":[],'+raw[1:]
        elif name in ("float","bool","nan"):
            bad=raw.replace("[1, 30]","["+{"float":"1.0","bool":"true","nan":"NaN"}[name]+", 30]",1)
        else:
            if name=="identity":a["rows"][2][1]+=1
            if name=="omit":a["rows"].pop()
            if name=="margin":a["margins"][-1][0]*=-1
            if name=="radical":a["quadratic"][-1][2]*=-1
            bad=json.dumps(a)
        require(bad!=raw,"negative control")
        try:verify(bad,c)
        except ValueError as err:print("REJECT",name,err)
        else:raise ValueError(name)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    dest=ROOT/"realignment.json"
    out=compute()
    if args.generate:
        dest.write_text(json.dumps(out,separators=(",",":"))+"\n")
    verify(dest.read_text(),out)
    print("coefficient lists",out["totals"],"exact threshold",out["quadratic"][-1])
    print("rational gaps",out["margins"])
    if args.tamper:tamper(out)
    print("VERIFIED realignment monomials and inequalities")
