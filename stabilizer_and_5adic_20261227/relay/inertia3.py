#!/usr/bin/env python3
"""Order-eight Frobenius with partial parity in inertia at three.

The active hyperplane has labels (d,v,t), with (d,v) on the parity
plane. A nonzero leading table must have opposite-disjoint support and
give five blocks of rank at most one. We enforce the two possible
parities of each left factor by linear equations over F3, then examine
projective points of the remaining kernel.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import argparse
import json
import sys
from local3 import ADD,MUL,W,NEG,I,E,power,total,check,field_checks
from pole3 import verify

ROOT=Path(__file__).resolve().parent
DIG=[tuple((v//3**i)%3 for i in range(4)) for v in E]
CUBE=bytes(power(v,3) for v in E)
KAPPA=next(v for v in range(1,81) if power(v,40)==2)
CELLS=tuple(product(I,repeat=2))
NONZERO=set((d,v,t) for d,v,t in product(I,repeat=3) if (d or v) and t)
NEGTRANS=NEG+bytes(175)


def opposite(x):
    return tuple(-t%5 for t in x)


def arrangements(e,r):
    def step(x):
        d,v,t=x
        return (-3*e*v)%5,d,(3*r*t)%5
    groups=[]
    seen=set()
    for x in sorted(NONZERO):
        if x in seen:
            continue
        row=[x]
        for _ in range(7):
            row.append(step(row[-1]))
        check(step(row[-1])==x and len(set(row))==8,"orbit order")
        alt=[opposite(z) for z in row]
        check(not(set(row)&set(alt)) and not(seen & set(row+alt)),"opposite orbits")
        seen.update(row+alt)
        groups.extend((row,alt))
    check(len(groups)==12 and seen==NONZERO,"hyperplane cover")
    return groups


def inverse(F):
    """Weyl inverse within the principal blocks, 25=1 in F3."""
    blocks=bytearray(125)
    for (d,v,t),u in F.items():
        for i,s in CELLS:
            j=25*i+5*s+(s+d)%5
            a=W[(-i*t-v*(s+3*d))%5]
            blocks[j]=ADD[blocks[j]][MUL[a][u]]
    return bytes(blocks)


def forward(c,d,v,t):
    return total(MUL[W[(i*t+v*(s+3*d))%5]][c[25*i+5*s+(s+d)%5]] for i,s in CELLS)


def columns(groups,kappa):
    cols=[]
    parity=power(kappa,40)
    for orbit in groups:
        for v in (1,3,9,27):
            z=v
            F={}
            for x in orbit:
                F[x]=z
                z=MUL[kappa][CUBE[z]]
            check(z==v,"eight-step consistency")
            c=inverse(F)
            check(all(forward(c,*x)==F.get(x,0) for x in product(I,repeat=3)),"inverse test")
            check(all(c[25*i+5*(-s%5)+(-t%5)]==MUL[parity][c[25*i+5*s+t]]
                      for i,s,t in product(I,repeat=3)),"two-sided parity")
            cols.append(c)
    return cols


def pair_mask(t):
    return (sum(1<<i for i,a in enumerate(t) if a==1),
            sum(1<<i for i,a in enumerate(t) if a==2))


def constraints(cols,i,sign):
    rows=[]
    for s in (0,1,2):
        if s==0 and sign==1:
            continue
        for t in I:
            x=25*i+5*s+t
            y=25*i+5*(-s%5)+t
            q=[DIG[ADD[c[x]][MUL[3-sign][c[y]]]] for c in cols]
            rows.extend(pair_mask(u) for u in zip(*q) if any(u))
    return rows


def difference(p,n,a,b):
    # Ternary digits packed as disjoint bit sets for +1 and -1.
    u=~(p|n)
    v=~(a|b)
    return (p&v)|(n&a)|(u&b),(n&v)|(p&b)|(u&a)


def extend(H,rows,mask):
    out=H.copy()
    for a,b in rows:
        p,n=a&mask,b&mask
        while p|n:
            bit=(p|n)&-(p|n)
            if n&bit:
                p,n=n,p
            if bit not in out:
                out[bit]=p,n
                if len(out)==24:
                    return out
                break
            x,y=out[bit]
            p,n=difference(p,n,x,y)
    return out


def basis(H,mask):
    free=mask^sum(H)
    v=[]
    while free:
        bit=free&-free
        free^=bit
        p,n=bit,0
        for k in sorted(H,reverse=True):
            a,b=H[k]
            t=(((a&p)|(b&n)).bit_count()-((a&n)|(b&p)).bit_count())%3
            if t==1:
                n|=k
            if t==2:
                p|=k
        check(not(p&n) and (p|n)&mask==(p|n),"basis digits")
        v.append((p,n))
    check(len(v)+len(H)==24,"kernel dimension")
    return v


def reduce_columns(cols,vs,pattern):
    out=[]
    for p,n in vs:
        values=[]
        for j,c in enumerate(cols):
            if p>>j&1:
                values.append(c)
            if n>>j&1:
                values.append(c.translate(NEGTRANS))
        c=bytes(total(q) for q in zip(*values))
        check(len(c)==125 and any(c),"nonzero column")
        for i,s,t in product(I,repeat=3):
            a=c[25*i+5*s+t]
            b=c[25*i+5*(-s%5)+t]
            check(a==MUL[1+((pattern>>i)&1)][b],"left parity")
        out.append(c)
    return out


def small(c,i):
    return bytes(c[25*i+5*s+t] for s,t in product(range(3),repeat=2))


def rank_ok(v):
    a,b,c,d,e,f,g,h,k=v
    m=MUL
    return (m[a][e]==m[b][d] and m[a][f]==m[c][d] and m[b][f]==m[c][e]
            and m[a][h]==m[b][g] and m[a][k]==m[c][g] and m[b][k]==m[c][h]
            and m[d][h]==m[e][g] and m[d][k]==m[f][g] and m[e][k]==m[f][h])


def plus(x,y):
    return bytes(ADD[a][b] for a,b in zip(x,y))


def projective(rows):
    # Point representative with the first nonzero coordinate equal to 1.
    values=[bytes(9)]
    for j,row in enumerate(rows[::-1]):
        more=[plus(v,row) for v in values]
        for i,w in enumerate(more):
            if rank_ok(w):
                yield i+len(values)
        if j+1<len(rows):
            values+=more+[plus(v,row) for v in more]


def at(rows,i):
    v=bytes(9)
    for c in rows[::-1]:
        i,k=divmod(i,3)
        if k:
            v=plus(v,c if k==1 else c.translate(NEGTRANS))
    return v


def test_kernel(cols,vs,pattern):
    q=reduce_columns(cols,vs,pattern)
    groups=[[small(c,i) for c in q] for i in I]
    order=sorted(I,key=lambda i:sum(any(v) for v in groups[i]),reverse=True)
    first=groups[order[0]]
    seen=[]
    survivors=[]
    if len(vs)>13:
        raise RuntimeError("large kernel "+str(len(vs)))
    ids=list(projective(first))
    seen.append(len(ids))
    for i in order[1:]:
        ids=[j for j in ids if rank_ok(at(groups[i],j))]
        seen.append(len(ids))
    for j in ids:
        matrix=bytes(x for i in I for x in at(groups[i],j))
        survivors.append([j,list(matrix)])
    return seen,survivors


def inspect(cols,signs,which,verbose):
    mask=sum(15<<(8*j+4*((which>>j)&1)) for j in range(6))
    check(mask.bit_count()==24,"selected coordinates")
    dims=[0]*32
    checks=[]
    def split(i,H,pattern):
        if i==5:
            vs=basis(H,mask)
            dims[pattern]=len(vs)
            seen,found=test_kernel(cols,vs,pattern)
            checks.append([pattern,seen,found])
            return
        for toggle in (0,1):
            h=extend(H,signs[i][toggle],mask)
            if len(h)<24:
                split(i+1,h,pattern+(toggle<<i))
    split(0,{},0)
    if verbose and any(row[-1] for row in checks):
        print("survivors",which,[(p,z) for p,z,w in checks if w],flush=True,file=sys.stderr)
    return [which,dims,checks]


def controls():
    for a,b in product(range(3),repeat=2):
        p,n=pair_mask((a,))
        x,y=pair_mask((b,))
        check(difference(p,n,x,y)==pair_mask(((a-b)%3,)),"ternary subtraction")
    v=[bytes([1,0,0,0,0,0,0,0,0]),bytes([0,0,0,0,1,0,0,0,0]),
       bytes([0,0,0,0,0,0,0,0,1])]
    check(list(projective(v))==[1,3,9],"rank positive and negative")
    check(all(rank_ok(at(v,t))==(t in (1,2,3,6,9,18)) for t in range(1,27)),"diagonal minors")
    check(power(KAPPA,40)==2 and len({MUL[KAPPA][MUL[a][a]] for a in range(1,81)})==40,
          "nonsquare")


def compute(verbose=False):
    field_checks()
    controls()
    data=[]
    for e,r,kappa in product((1,-1),(1,-1),(1,KAPPA)):
        groups=arrangements(e,r)
        cols=columns(groups,kappa)
        signs=[[constraints(cols,i,t) for t in (1,2)] for i in I]
        rows=[inspect(cols,signs,n,verbose) for n in range(64)]
        dims=Counter(d for n,di,checks in rows for d in di)
        starts=sum((3**d-1)//2*m for d,m in dims.items())
        counts=[sum(v[i] for _,_,q in rows for p,v,w in q) for i in I]
        if verbose:
            print("case",e,r,kappa,sorted(dims.items()),starts,counts,flush=True,file=sys.stderr)
        data.append([e,r,kappa,sorted([d,m] for d,m in dims.items()),starts,counts,rows])
    return dict(kappa=KAPPA,cases=data,total=[sum(row[4] for row in data)]+
                [sum(row[5][i] for row in data) for i in I])


def tamper(c):
    raw=json.dumps(c)
    for mode in ("duplicate","decimal","boolean","nan","sign","orient","multiplier",
                 "dim","mass","points","count","pattern","rank","omit","sum"):
        q=json.loads(raw)
        if mode=="duplicate":
            bad='{"cases":[],'+raw[1:]
        elif mode in ("decimal","boolean","nan"):
            key='"kappa": '+str(c["kappa"])
            bad=raw.replace(key,'"kappa": '+{"decimal":str(c["kappa"])+".0",
                                                "boolean":"true","nan":"NaN"}[mode],1)
        else:
            if mode=="sign":q["cases"][0][0]*=-1
            if mode=="orient":q["cases"][0][1]*=-1
            if mode=="multiplier":q["cases"][-1][2]^=1
            if mode=="dim":q["cases"][0][3][0][0]+=1
            if mode=="mass":q["cases"][0][3][0][1]-=1
            if mode=="points":q["cases"][0][4]+=1
            if mode=="count":q["cases"][-1][5][2]+=1
            if mode=="pattern":q["cases"][0][-1][1][0]^=1
            if mode=="rank":q["cases"][0][-1][1][1][2]^=1
            if mode=="omit":q["cases"][-1][-1].pop()
            if mode=="sum":q["total"][-1]+=1
            bad=json.dumps(q)
        check(raw!=bad,"tamper setup")
        try:
            verify(bad,c)
        except ValueError as err:
            print("REJECT",mode,err)
        else:
            raise RuntimeError(mode)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    cli.add_argument("--verbose",action="store_true")
    args=cli.parse_args()
    dest=ROOT/"inertia3.json"
    result=compute(args.verbose)
    if args.generate:
        dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
    verify(dest.read_text(),result)
    for t in result["cases"]:
        print("orientation",t[:3],"nullities",t[3],"points",t[4],"after minors",t[5])
    print("totals",result["total"])
    if args.tamper:
        tamper(result)
    print("VERIFIED leading hyperplane tables for order-eight Frobenius")
