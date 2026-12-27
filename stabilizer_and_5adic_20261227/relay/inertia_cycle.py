#!/usr/bin/env python3
"""Order-eight linear part with a simultaneous affine five-cycle:
rank test in F(3^20), after support equations are solved over F3.
No input to this script is read from upstream JSON.
"""
from collections import Counter
from itertools import product,combinations
from pathlib import Path
import argparse
import json
from inertia3 import (arrangements,columns,constraints,extend,basis,reduce_columns,
                      KAPPA,pair_mask,controls,field_checks,check,I,MUL,NEG,ADD,DIG,power)
from cycle3 import Field
from cycle_finalists import add,times,emit,power20,ZERO,ONE
from pole3 import verify

ROOT=Path(__file__).resolve().parent
P=tuple(product(range(3),repeat=2))
PAIRS=tuple(combinations(range(3),2))
MINORS=tuple((3*i+k,3*j+l,3*i+l,3*j+k) for (i,j),(k,l) in product(PAIRS,repeat=2))


def neg(x):
    return bytes(NEG[a] for a in x)


def lift(c,delta):
    # Actual block at i=0. The five small deconvolved blocks are
    # NOT required to have rank one individually.
    z=[]
    for s,t in P:
        q=ZERO
        for i in I:
            u=c[25*i+5*s+t]
            q=add(q,bytes(MUL[u][a] for a in delta[-i%5]))
        z.append(q)
    return z


def quadratic(w):
    return tuple(add(times(w[a],w[b]),neg(times(w[c],w[d]))) for a,b,c,d in MINORS)


def matrix(rows):
    n=len(rows)
    seq=tuple((i,j) for i in range(n) for j in range(i,n))
    q=[quadratic(u) for u in rows]
    coeff=[]
    for i,j in seq:
        if i==j:
            v=q[i]
        else:
            a=quadratic([add(x,y) for x,y in zip(rows[i],rows[j])])
            v=[add(t,neg(add(r,s))) for t,r,s in zip(a,q[i],q[j])]
        coeff.append(tuple(d for a in v for b in a for d in DIG[b]))
    equations=[pair_mask(z) for z in zip(*coeff) if any(z)]
    return seq,equations


def relation(v,p,n):
    a,b=v
    return (((a&p)|(b&n)).bit_count()-((b&p)|(a&n)).bit_count())%3


def signs(x):
    return (x>0)-(x<0)


def projectives(n):
    for i in range(n):
        for u in product((0,1,2),repeat=n-i-1):
            yield (0,)*i+(1,)+u


def solve(rows,controls=False):
    seq,eq=matrix(rows)
    answers=[]
    passed=[]
    # A tree of the original homogeneous quadratic equations. Each
    # equation tests all projective points still under consideration.
    candidates=list(projectives(len(rows)))
    check(len(candidates)==(3**len(rows)-1)//2,"projective size")
    masks=[pair_mask(tuple((x[i]*x[j])%3 for i,j in seq)) for x in candidates]
    ids=list(range(len(masks)))
    for j,(p,n) in enumerate(eq):
        z=[k for k in ids if not relation(masks[k],p,n)]
        if len(z)<len(ids):
            passed.append([j,len(z)])
        ids=z
        if not ids:break
    for k in ids:
        x=candidates[k]
        v=[ZERO]*9
        for w,a in zip(rows,x):
            if a:
                v=[add(b,c if a==1 else neg(c)) for b,c in zip(v,w)]
        check(all(u==ZERO for u in quadratic(v)),"polarization")
        answers.append(list(x))
    return len(eq),passed,answers


def normalized(delta):
    for j in I:
        check(power20(delta[j],3)==delta[(j+1)%5],"normal basis powers")
    # A two-dimensional linear family. Its two axis points are rank
    # one while the other two projective points are not.
    e=[ZERO]*9
    v=[ZERO]*9
    e[0]=delta[0]
    v[4]=delta[3]
    check(solve([e,v])[2]==[[1,0],[0,1]],"projective controls")
    u=[ZERO]*9
    u[0]=u[1]=delta[3]
    v=[ZERO]*9
    v[3]=v[4]=delta[1]
    check(len(solve([u,v])[2])==4,"common right factor")
    # Check identification of the physical Frobenius orbit.
    for j in I:
        check(power20(delta[j],3**8)==delta[(j+3)%5],"translation by 3")


def compute():
    field_checks()
    controls()
    B=Field()
    delta=[emit((x,0)) for x in B.e]
    normalized(delta)
    cases=[]
    for e,kappa in product((1,-1),(1,KAPPA)):
        groups=arrangements(e,1)
        cols=columns(groups,kappa)
        rules=[[constraints(cols,i,t) for i in I] for t in (1,2)]
        items=[]
        for j in range(64):
            mask=sum(15<<(8*i+4*((j>>i)&1)) for i in range(6))
            for sign in (1,2):
                H={}
                for condition in rules[sign-1]:
                    H=extend(H,condition,mask)
                V=basis(H,mask)
                d=len(V)
                if not d:
                    items.append([j,sign,0,0,[],[]])
                    continue
                full=reduce_columns(cols,V,31*(sign-1))
                rows=[lift(c,delta) for c in full]
                check(all(any(y!=ZERO for y in x) for x in rows),"first block injectivity")
                n,res,hits=solve(rows)
                items.append([j,sign,d,n,res,hits])
        ds=Counter(t[2] for t in items)
        points=sum((3**d-1)//2*s for d,s in ds.items())
        cnt=sum(len(row[-1]) for row in items)
        cases.append([e,kappa,sorted([d,s] for d,s in ds.items()),points,cnt,items])
    return dict(normal=list(B.e),cases=cases,total=[sum(t[k] for t in cases) for k in (3,4)])


def tamper(c):
    raw=json.dumps(c)
    for key in ("duplicate","decimal","nan","boolean","normal","sign","kernel","mono","point","sum","omit"):
        q=json.loads(raw)
        if key=="duplicate":bad='{"cases":[],'+raw[1:]
        elif key in ("decimal","nan","boolean"):
            z=str(c["normal"][0])
            bad=raw.replace('"normal": ['+z,'"normal": ['+{"decimal":z+".0","nan":"NaN","boolean":"true"}[key])
        else:
            if key=="normal":q["normal"][1]^=1
            if key=="sign":q["cases"][0][0]*=-1
            if key=="kernel":q["cases"][2][5][1][2]+=1
            if key=="mono":q["cases"][0][5][3][3]+=1
            if key=="point":q["cases"][0][5][0][-1].append([1])
            if key=="sum":q["total"][0]-=1
            if key=="omit":q["cases"][-1][-1].pop()
            bad=json.dumps(q)
        check(raw!=bad,"tamper setup")
        try:verify(bad,c)
        except ValueError as err:print("REJECT",key,err)
        else:raise RuntimeError(key)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    out=compute()
    dest=ROOT/"inertia_cycle.json"
    if args.generate:
        dest.write_text(json.dumps(out,separators=(",",":"))+"\n")
    verify(dest.read_text(),out)
    for t in out["cases"]:print("case",t[:5])
    print("totals",out["total"])
    if args.tamper:tamper(out)
    print("VERIFIED order-eight linear action with translation")
