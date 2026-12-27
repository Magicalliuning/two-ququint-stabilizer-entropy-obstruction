#!/usr/bin/env python3
"""Partial parity in order 24, with optional translation of order five.
All coefficients are integers. F(3^12) = F81[r]/(r^3-r-1).
With translation the PHYSICAL minor calculations use F(3^60).
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
import argparse
import json
import sys
from inertia3 import (NONZERO,opposite,controls,field_checks,check,I,W,KAPPA,
                      CUBE,MUL,NEG,ADD,DIG,power,inverse,forward,constraints,
                      extend,basis,reduce_columns,pair_mask,small)
from inertia_cycle import (lift,normalized,MINORS,projectives,relation)
from cycle3 import Field
from cycle_finalists import add,times,emit,power20,ZERO,ONE
from pole3 import verify

ROOT=Path(__file__).resolve().parent
TRI=range(3)
J=range(4)
DZ=(0,0,0)


def traces(e):
    out=[]
    for b in I:
        x=(1,0)
        for j in range(1,25):
            u,v=x
            x=(-3*e*v)%5,(u+b*v)%5
            if x==(1,0):
                if j==24:out.append(b)
                break
    return out


def arrangements(e,r,b):
    def step(x):
        d,v,t=x
        return (-3*e*v)%5,(d+b*v)%5,(3*r*t)%5
    groups=[]
    seen=set()
    for x in sorted(NONZERO):
        if x in seen:continue
        row=[x]
        for _ in range(23):
            row.append(step(row[-1]))
        check(step(row[-1])==x and len(set(row))==24,"order 24")
        check(row[12]==((-x[0])%5,(-x[1])%5,x[2]),"plane parity")
        alt=[opposite(z) for z in row]
        check(not(set(row)&set(alt)) and not(seen & set(row+alt)),"opposite orbits")
        seen.update(row+alt)
        groups.extend((row,alt))
    check(len(groups)==4 and seen==NONZERO,"hyperplane cover")
    return groups


def cube(x):
    # r^3=r+1, (r+1)^2=r^2-r+1
    a,b,c=(CUBE[t] for t in x)
    return ADD[a][ADD[b][c]],ADD[b][NEG[c]],c


def scale(k,u):
    return tuple(MUL[k][x] for x in u)


def columns(groups,kappa):
    planes=[[],[],[]]
    parity=power(kappa,40)
    for orbit in groups:
        for h,j in product(TRI,J):
            v=tuple(3**j if h==i else 0 for i in TRI)
            z=v
            F={}
            for x in orbit:
                F[x]=z
                z=scale(kappa,cube(z))
            check(z==v,"24-step consistency")
            for h0 in TRI:
                c=inverse({k:a[h0] for k,a in F.items()})
                check(all(forward(c,*x)==F.get(x,DZ)[h0] for x in product(I,repeat=3)),"inverse")
                check(all(c[25*i+5*(-s%5)+(-t%5)]==MUL[parity][c[25*i+5*s+t]]
                          for i,s,t in product(I,repeat=3)),"two-sided parity")
                planes[h0].append(c)
    return planes


def combine(planes,V,pattern):
    # Combine three limbs together. A zero limb is allowed.
    out=[]
    for pos,neg in V:
        group=[]
        for cols in planes:
            v=bytearray(125)
            for j,c in enumerate(cols):
                if (pos|neg)>>j&1:
                    u=1 if pos>>j&1 else 2
                    v=bytearray(ADD[a][MUL[u][b]] for a,b in zip(v,c))
            for i,s,t in product(I,repeat=3):
                a=v[25*i+5*s+t]
                b=v[25*i+5*(-s%5)+t]
                check(a==MUL[1+((pattern>>i)&1)][b],"left parity")
            group.append(bytes(v))
        check(any(map(any,group)),"nonzero kernel vector")
        out.append(group)
    return out


def cubic_product(x,y,plus,mul):
    a,b,c=x
    d,e,f=y
    cross=plus(mul(b,f),mul(c,e))
    last=mul(c,f)
    return (plus(mul(a,d),cross),
            plus(plus(mul(a,e),mul(b,d)),plus(cross,last)),
            plus(plus(mul(a,f),mul(b,e)),plus(mul(c,d),last)))


def plus(a,b):
    return ADD[a][b]


def mul(a,b):
    return MUL[a][b]


def digits(x,cycle):
    for a in x:
        if cycle:
            for v in a:
                yield from DIG[v]
        else:
            yield from DIG[a]


def matrix(rows,cycle):
    # All 2x2 minors of the 3x3 parity coordinates, polarized over F3.
    p,m=(add,times) if cycle else (plus,mul)
    def quadratic(row):
        coeff=[]
        for a,b,c,d in MINORS:
            t=cubic_product(row[a],row[b],p,m)
            u=cubic_product(row[c],row[d],p,m)
            coeff.extend((r-s)%3 for r,s in zip(digits(t,cycle),digits(u,cycle)))
        return bytes(coeff)
    Q=[quadratic(u) for u in rows]
    coeff=[]
    for i,u in enumerate(rows):
        for j in range(i,len(rows)):
            if i==j:
                w=Q[i]
            else:
                v=rows[j]
                y=quadratic([tuple(map(p,r,s)) for r,s in zip(u,v)])
                w=bytes((t-r-s)%3 for t,r,s in zip(y,Q[i],Q[j]))
            coeff.append(w)
    return [pair_mask(t) for t in zip(*coeff) if any(t)]


@lru_cache(maxsize=None)
def monomials(d):
    if d>11:raise ValueError("dimension "+str(d))
    seq=[(i,j) for i in range(d) for j in range(i,d)]
    out=[pair_mask([(x[i]*x[j])%3 for i,j in seq]) for x in projectives(d)]
    check(len(out)==(3**d-1)//2,"projective cardinality")
    return out


def eliminate(rows,cycle,ids):
    masks=monomials(len(rows))
    eq=matrix(rows,cycle)
    for p,n in eq:
        ids=[i for i in ids if not relation(masks[i],p,n)]
        if not ids:break
    return len(eq),ids


def test_rows(cols,delta,cycle):
    n=len(cols)
    ids=list(range(len(monomials(n))))
    filters=[]
    if cycle:
        rows=[list(zip(*(lift(c,delta) for c in v))) for v in cols]
        check(all(any(y!=ZERO for a in u for y in a) for u in rows),"injective physical block")
        size,ids=eliminate(rows,True,ids)
        filters.append([size,len(ids)])
    else:
        for j in I:
            rows=[list(zip(*(small(c,j) for c in v))) for v in cols]
            size,ids=eliminate(rows,False,ids)
            filters.append([size,len(ids)])
            if not ids:break
    return filters,ids


def check_arithmetic(delta):
    controls()
    field_checks()
    normalized(delta)
    r=(0,1,0)
    check(cube(r)==(1,1,0),"Artin-Schreier")
    for x in ((1,2,3),(42,70,69),r,(0,0,KAPPA)):
        q=cubic_product(x,x,plus,mul)
        check(cubic_product(q,x,plus,mul)==cube(x),"cubic multiplication")
        y=x
        for j in range(12):
            y=cube(y)
            if j==3:check(x!=y,"proper extension")
        check(y==x,"Frobenius 12")
    for cycle in (False,True):
        o=(ONE,ZERO,ZERO) if cycle else (1,0,0)
        v=(ZERO,delta[2],delta[4]) if cycle else (0,5,12)
        z=(ZERO,ZERO,ZERO) if cycle else DZ
        a=[z]*9
        b=[z]*9
        a[0]=o
        b[4]=v
        check(eliminate([a,b],cycle,list(range(4)))[1]==[0,3],"distinct axes")
        b[4]=z
        b[3]=v
        check(len(eliminate([a,b],cycle,list(range(4)))[1])==4,"rank one line")


def compute(cycle,verbose=False):
    B=Field()
    delta=[emit((x,0)) for x in B.e]
    check_arithmetic(delta)
    out=[]
    for e in (1,-1):
        ts=traces(e)
        check(len(ts)==2,"two primitive traces")
        for r,b,kappa in product((1,) if cycle else (1,-1),ts,(1,KAPPA)):
            groups=arrangements(e,r,b)
            cols=columns(groups,kappa)
            rules=[[[v for c in cols for v in constraints(c,i,t)] for i in I] for t in (1,2)]
            rows=[]
            for j in range(4):
                mask=sum(4095<<(24*i+12*((j>>i)&1)) for i in range(2))
                check(mask.bit_count()==24,"24 parameters")
                for pattern in ((0,31) if cycle else range(32)):
                    H={}
                    for i in I:
                        H=extend(H,rules[(pattern>>i)&1][i],mask)
                    V=basis(H,mask)
                    filters,ids=[],[]
                    if V:
                        full=combine(cols,V,pattern)
                        filters,ids=test_rows(full,delta,cycle)
                    rows.append([j,pattern,len(V),filters,ids])
            ds=Counter(t[2] for t in rows)
            points=sum((3**d-1)//2*s for d,s in ds.items())
            cnt=sum(len(row[-1]) for row in rows)
            z=[e,r,b,kappa,sorted([d,s] for d,s in ds.items()),points,cnt,rows]
            if verbose:print(z[:-1],file=sys.stderr,flush=True)
            out.append(z)
    return dict(translated=int(cycle),normal=list(B.e),cases=out,
                total=[sum(t[k] for t in out) for k in (5,6)])


def tamper(c):
    raw=json.dumps(c)
    for key in ("duplicate","decimal","nan","boolean","cycle","trace","sign","kernel","minor","point","sum","omit"):
        q=json.loads(raw)
        if key=="duplicate":bad='{"cases":[],'+raw[1:]
        elif key in ("decimal","nan","boolean"):
            z=str(c["normal"][0])
            bad=raw.replace('"normal": ['+z,'"normal": ['+{"decimal":z+".0","nan":"NaN","boolean":"true"}[key])
        else:
            if key=="cycle":q["translated"]^=1
            if key=="trace":q["cases"][1][2]+=1
            if key=="sign":q["cases"][0][0]*=-1
            if key=="kernel":q["cases"][2][-1][1][2]+=1
            if key=="minor":q["cases"][0][-1][3][3].append([1,1])
            if key=="point":q["cases"][0][-1][0][-1].append(1)
            if key=="sum":q["total"][0]-=1
            if key=="omit":q["cases"][-1][-1].pop()
            bad=json.dumps(q)
        check(raw!=bad,"mutation")
        try:verify(bad,c)
        except ValueError as err:print("REJECT",key,err)
        else:raise RuntimeError(key)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    for key in ("generate","cycle","tamper","verbose"):
        cli.add_argument("--"+key,action="store_true")
    args=cli.parse_args()
    out=compute(args.cycle,args.verbose)
    dest=ROOT/("inertia24_cycle.json" if args.cycle else "inertia24.json")
    if args.generate:
        dest.write_text(json.dumps(out,separators=(",",":"))+"\n")
    verify(dest.read_text(),out)
    for t in out["cases"]:print("case",t[:-1])
    print("totals",out["total"])
    if args.tamper:tamper(out)
    print("VERIFIED order-24 linear action",out["translated"])
