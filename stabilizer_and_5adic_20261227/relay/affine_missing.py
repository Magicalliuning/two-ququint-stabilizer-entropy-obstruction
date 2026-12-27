#!/usr/bin/env python3
"""A missing parabola for a transposed fixed-point-free shear.
The entries of real subfield D are integers 0..242; D[eta] uses pairs.
No certificate is considered a source of candidates.
"""
from itertools import product
from pathlib import Path
import argparse
import json
import sys
from affine_shear import U,compute as regenerate
from shear_diag import ft
from cycle3 import Field,check,I
from negation_lift import CUBE,MUL
from pole3 import verify

ROOT=Path(__file__).resolve().parent
ZERO=(0,0)
ONE=(1,0)


class Ext:
    def __init__(self,B):
        self.B=B
        self.prod=B.product9
        self.inv=[0]+[B.mul[t].index(1) for t in range(1,243)]
        self.circles=[[] for _ in range(243)]
        self.allowed=[[] for _ in range(243)]
        self.options=set()
        for z in product(range(243),repeat=2):
            c=self.norm(z)
            self.circles[c].append(z)
            q=B.norm9(z)
            r=bytes(CUBE[a] for a in q)
            if all(MUL[ft(q,k)][ft(r,-k)]==2 for k in I):
                self.allowed[c].append(z)
                self.options.add(z)
        check(self.circles[0]==[ZERO] and all(len(s)==244 for s in self.circles[1:]),
              "norm fibers")
        check(len(self.options)==320 and ZERO not in self.options,"allowed sums")
        for z in self.options:
            check(self.star(z) in self.options and self.trace(z)!=ZERO,"closure")
            check((self.trace(z)[0]**2+self.trace(z)[1]**2)%3==2,"zero frequency")
            check(self.prod(z,self.inverse(z))==ONE,"inverse")

    def plus(self,z,w):
        a=self.B.add
        return a[z[0]][w[0]],a[z[1]][w[1]]

    def sum(self,v):
        s=ZERO
        for u in v:
            s=self.plus(s,u)
        return s

    def norm(self,z):
        a,b=z
        return self.B.add[self.B.mul[a][a]][self.B.mul[b][b]]

    def scale(self,v,z):
        u=self.B.mul[v]
        return u[z[0]],u[z[1]]

    def star(self,z):
        return z[0],self.B.neg[z[1]]

    def trace(self,z):
        return self.B.trace[z[0]],self.B.trace[z[1]]

    def inverse(self,z):
        check(z!=ZERO,"nonzero divisor")
        return self.scale(self.inv[self.norm(z)],self.star(z))

    def grid(self,z):
        return [self.B.tau(z[(s-U[i])%5],i) for i in I for s in I]

    def corr(self,z):
        g=self.grid(z)
        h=[self.star(q) for q in g]
        for e,t in product(I,repeat=2):
            a=self.sum(self.prod(g[i*5+s],h[((i+e)%5)*5+(s+t)%5])
                       for i,s in product(I,repeat=2))
            if a!=((2,0) if e==t==0 else ZERO):
                return False
        return True

    def verify_factors(self,p,u,v,w,z2):
        # Rebuild actual x,y in D[eta] with y=star(x).
        x=[ZERO,self.circles[p[1]][0]]
        for r in (u,v,w):
            x.append(self.star(self.prod(r,self.inverse(x[-1]))))
        y=[self.star(a) for a in x]
        check([self.prod(a,b) for a,b in zip(x,y)]==[(q,0) for q in p],"factor diagonal")
        check([self.prod(x[j],y[(j+2)%5]) for j in I]==z2,"second-step factors")


def test(T,p):
    j=p.index(0)
    p=p[j:]+p[:j]
    check(p[0]==0 and all(p[1:]),"one missing")
    B=T.B
    mul,inv=B.mul,T.inv
    n,m,h=[mul[p[k]][p[k+1]] for k in (1,2,3)]
    obs=[244**3,0,0,0,0,0]
    hits=[]
    tr=bytes(B.trace[mul[n][a]] for a in range(243))
    for r in T.circles[mul[h][inv[n]]]:
        if tr[r[0]] or tr[r[1]]:
            continue
        obs[1]+=244**2
        rc=T.star(r)
        for s in T.circles[mul[m][inv[n]]]:
            a,b=T.plus(T.star(s),T.prod(s,rc))
            if tr[a] or tr[b]:
                continue
            obs[2]+=244
            coef=T.plus(ONE,T.plus(r,s))
            if coef==ZERO:
                continue
            norm=mul[n][T.norm(coef)]
            recip=T.inverse(coef)
            for q in T.allowed[norm]:
                obs[3]+=1
                u=T.prod(q,recip)
                v=T.prod(u,s)
                w=T.prod(u,r)
                check((T.norm(u),T.norm(v),T.norm(w))==(n,m,h),"three norms")
                check(T.sum((u,v,w))==q,"k=0 sum")
                a=T.prod(u,v)
                b=T.prod(v,w)
                c=T.star(T.prod(a,w))
                z=[ZERO,T.scale(inv[p[2]],a),T.scale(inv[p[3]],b),
                   ZERO,T.scale(inv[m],c)]
                if T.sum(z) not in T.options:
                    continue
                obs[4]+=1
                T.verify_factors(p,u,v,w,z)
                if T.corr([ZERO,u,v,w,ZERO]) and T.corr(z):
                    obs[5]+=1
                    hits.append([list(u),list(v),list(w)])
    return obs,hits


def compute(verbose):
    tables=regenerate()
    T=Ext(Field())
    out=[]
    two=[]
    for p in tables["rows"]:
        if not 0 in p:
            continue
        if p.count(0)==2:
            cnt=[sum(bool(p[j] and p[(j+d)%5]) for j in I) for d in (1,2)]
            check(sorted(cnt)==[1,2],"single edge")
            two.append([p,cnt])
        else:
            obs,hits=test(T,p)
            if verbose and (len(out)%25==0 or hits):
                print("row",len(out),obs,file=sys.stderr,flush=True)
            out.append([p,obs,hits])
    check(len(out)==477 and len(two)==7,"all missing rows")
    return dict(normal=list(T.B.e),one=out,two=two,profiles=len(T.options),
                totals=[sum(v[1][j] for v in out) for j in range(6)])


def tamper(c):
    raw=json.dumps(c)
    for name in ("duplicate","decimal","nan","bool","normal","sign","omit","row","hit","single","sum"):
        a=json.loads(raw)
        if name=="duplicate":bad='{"one":[],'+raw[1:]
        elif name in ("decimal","nan","bool"):
            bad=raw.replace('"profiles": 320','"profiles": '+{"decimal":"320.0","nan":"NaN","bool":"true"}[name])
        else:
            if name=="normal":a["normal"][0]^=1
            if name=="sign":a["one"][0][1][2]*=-1
            if name=="omit":a["one"].pop()
            if name=="row":a["one"][3][0][1]^=1
            if name=="hit":a["one"][0][2].append([0,0])
            if name=="single":a["two"][1][1][0]+=1
            if name=="sum":a["totals"][4]^=1
            bad=json.dumps(a)
        check(raw!=bad,"negative control")
        try:verify(bad,c)
        except ValueError as err:print("REJECT",name,err)
        else:raise RuntimeError(name)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    for key in ("generate","tamper","verbose"):
        cli.add_argument("--"+key,action="store_true")
    args=cli.parse_args()
    out=compute(args.verbose)
    dest=ROOT/"affine_missing.json"
    if args.generate:
        dest.write_text(json.dumps(out,separators=(",",":"))+"\n")
    verify(dest.read_text(),out)
    print("missing one",len(out["one"]),"missing two",len(out["two"]),"profiles",out["profiles"])
    print("totals",out["totals"])
    if args.tamper:tamper(out)
    print("VERIFIED transposed affine shear, missing parabolas")
