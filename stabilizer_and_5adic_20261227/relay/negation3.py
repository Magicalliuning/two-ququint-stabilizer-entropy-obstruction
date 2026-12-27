#!/usr/bin/env python3
"""Time and Fourier support bounds in the negation-twisted local problem.

Only a superset of the possible supports is required. The matrices whose
ranks we use live over F81. Their ranks are unchanged by field extension.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import argparse
import json

from local3 import ADD, MUL, NEG, W, power, check, field_checks
from pole3 import verify

ROOT=Path(__file__).resolve().parent
I=range(5)
G=range(25)


def add(a,b):
    return 5*((a//5+b//5)%5)+(a+b)%5


def times(a,k):
    return 5*(a//5*k%5)+a*k%5


def dot(a,b):
    return (a//5*(b//5)+a%5*(b%5))%5


OPP=[times(i,-1) for i in G]
REPS=[i for i in G if i<OPP[i]]
RAYS=[1,5,6,7,8,9]
FT=[bytes(W[dot(v,s)] for v in G) for s in G]
SCALE=[MUL[power(a,79)]+bytes(175) for a in range(81)]


def bits(seq):
    w=0
    for s in seq:
        w|=1<<s
    return w


def positions(w):
    return [s for s in G if (w>>s)&1]


def row_patterns():
    # A and B are disjoint, stable under simultaneous negation. A row
    # not through the origin determines its opposite row completely.
    zero=set()
    pair=set()
    for colors in product(range(3),repeat=5):
        f=bits(k for k in I if colors[k]==1 and colors[(k+1)%5]==2)
        if colors[1:]==colors[:0:-1]:
            zero.add(f)
        g=bits(k for k in I if colors[(-k)%5]==1 and colors[(-k-1)%5]==2)
        pair.add(f|(g<<5))
    def maximal(values):
        return sorted(w for w in values if not any((u&w)==w and u!=w for u in values))
    z,p=maximal(zero),maximal(pair)
    check(len(z)==2 and len(p)==10,"maximal row masks")
    return z,p


def time_masks(z,p):
    for a,b,c in product(z,p,p):
        yield a|((b&31)<<5)|((b>>5)<<20)|(c<<10)


def forbidden():
    # No zero frequency. Select one forbidden signed pair on each line.
    for r in product((1,2),repeat=6):
        yield sorted([0]+[times(v,m*k) for v,m in zip(RAYS,r) for k in (1,-1)])


def allowed_ends(g,rows):
    # Reduce columns. Augment by a 10x10 identity to read off a kernel
    # basis, marking every time coordinate appearing in any dependency.
    n=len(g)
    m=len(rows)
    basis={}
    supp=0
    for j,s in enumerate(g):
        a=bytes(FT[s][v] for v in rows)+bytes(int(j==k) for k in range(n))
        for i,b in basis.items():
            if a[i]:
                neg=MUL[NEG[a[i]]]
                a=bytes(ADD[x][neg[y]] for x,y in zip(a,b))
        i=next((k for k in range(m) if a[k]),None)
        if i is None:
            supp|=bits(t for t,x in zip(g,a[m:]) if x)
        else:
            basis[i]=a.translate(SCALE[a[i]])
    return n-len(basis),supp


def linear_stage():
    z,p=row_patterns()
    T=sorted(time_masks(z,p))
    F=list(forbidden())
    check(len(set(T))==200 and all(t.bit_count()==10 for t in T),"time count")
    check(len({tuple(s) for s in F})==64 and all(len(set(s))==13 for s in F),"spectral count")
    dimension=Counter()
    by_mask=[]
    upper=set()
    for t in T:
        g=positions(t)
        rec=[]
        for r in F:
            k,w=allowed_ends(g,r)
            check((w&t)==w and bool(w)==bool(k),"kernel support")
            dimension[k]+=1
            if w:
                upper.add(w)
            rec.append([k,w])
        by_mask.append([t,rec])
    candidates={0}
    for w in upper:
        u=w
        while u:
            if sum(bool((u>>(5*i))&31) for i in I)>=4:
                candidates.add(u)
            u=(u-1)&w
    check(dimension=={0:10240,1:1800,2:560,3:160,4:40},"kernel dimensions")
    check(len(upper)==360 and len(candidates)==6481,"upper sets")
    tab=dict(central=z,paired=p,dimensions=[dimension[i] for i in range(5)],
             unions=len(upper),upper=len(candidates),matrix=by_mask)
    return candidates,tab


PARALLELS=[[bits(x for x in G if dot(x,v)==i) for i in I] for v in RAYS]


def classify(a,b):
    for k,row in enumerate(PARALLELS):
        occ=[j for j,m in enumerate(row) if (m&a)==m or (m&b)==m]
        if len(occ)>=2:
            return [2,k,occ]
    for k,row in enumerate(PARALLELS):
        for j,(x,y) in enumerate(((a,b),(b,a))):
            if x==row[0]:
                for i,m in enumerate(row[1:],1):
                    if (m&y).bit_count()==4:
                        return [1,k,j,i]
    raise ValueError("uncovered endpoint pair "+str((a,b)))


def global_stage(candidates):
    # Reindex the test for horizontal (0,1) to d. The first basis vector
    # can be any vector independent of d.
    opts=[]
    for d in REPS:
        e=1 if d>=5 else 5
        t=[add(times(e,s//5),times(d,s%5)) for s in G]
        check(sorted(t)==list(G) and t[1]==d,"coordinate change")
        opts.append({bits(t[i] for i in positions(u)) for u in candidates})
    # Negation has 13 orbits on the plane. Enumerate each unordered pair
    # of nonempty disjoint unions of these orbits once.
    points=[0]+REPS
    limit=1<<len(points)
    full=limit-1
    orbit=[(1<<i)|(1<<OPP[i]) for i in points]
    lift=[sum(orb for j,orb in enumerate(orbit) if (u>>j)&1) for u in range(limit)]
    check(len(set(lift))==8192 and lift[full]==(1<<25)-1,"endpoint subsets")
    shift=[[bits(add(s,OPP[d]) for s in positions(v)) for v in lift] for d in REPS]
    tests=list(zip(shift,opts))
    hits=[0]*len(REPS)
    kind=Counter()
    out=[]
    for a in range(1,limit):
        u=lift[a]
        b=full^a
        while b>a:
            for k,(masks,allowed) in enumerate(tests):
                if (u&masks[b]) not in allowed:
                    hits[k]+=1
                    break
            else:
                v=lift[b]
                reason=classify(u,v)
                out.append([u,v,reason])
                kind[reason[0]]+=1
            b=(b-1)&(full^a)
    n=(3**13-2*2**13+1)//2
    check(sum(hits)+len(out)==n,"all disjoint pairs")
    check(kind=={2:1086,1:210},"final geometry")
    return dict(total=n,steps=REPS,rejected=hits,parallel=kind[2],central=kind[1],survivors=out)


def compute():
    field_checks()
    check(len({times(a,k) for a in RAYS for k in range(1,5)})==24,"frequency lines")
    choices,tab=linear_stage()
    return dict(linear=tab,endpoints=global_stage(choices))


def controls(result):
    raw=json.dumps(result)
    for key in ("duplicate","float","nan","bool","center","pair","rank","coordinate",
                "omit","count","step","mask","witness","type"):
        doc=json.loads(raw)
        if key=="duplicate":
            changed='{"linear":{},'+raw[1:]
        elif key in ("float","nan","bool"):
            changed=raw.replace('"upper": 6481','"upper": '+{"float":"6481.0","nan":"NaN","bool":"true"}[key],1)
        else:
            t=doc["linear"]
            q=doc["endpoints"]
            if key=="center":
                t["central"].pop()
            elif key=="pair":
                t["paired"][1]^=8
            elif key=="rank":
                t["matrix"][0][1][1][0]+=1
            elif key=="coordinate":
                t["matrix"][-1][1][0][1]^=1
            elif key=="omit":
                q["survivors"].pop()
            elif key=="count":
                q["parallel"]-=1
            elif key=="step":
                q["steps"].reverse()
            elif key=="mask":
                q["survivors"][3][0]^=8
            elif key=="witness":
                q["survivors"][0][2][1]+=1
            else:
                q["survivors"][0][2][0]=False
            changed=json.dumps(doc)
        check(raw!=changed,"tamper test setup")
        try:
            verify(changed,result)
        except ValueError as err:
            print("REJECT",key,err)
        else:
            raise RuntimeError(key)
    check(allowed_ends([0,1],[0])==(1,3),"two equal columns")
    check(allowed_ends([0,1],[0,1])==(0,0),"invertible pair")
    check(allowed_ends([0,1,5],[0,1])==(1,33),"one independent column")
    try:
        classify(1,2)
    except ValueError:
        print("CONTROL three small Fourier ranks and an uncovered pair")
    else:
        raise RuntimeError("endpoint control")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    dest=ROOT/"negation3.json"
    result=compute()
    if args.generate:
        dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
    verify(dest.read_text(),result)
    t,q=result["linear"],result["endpoints"]
    print("kernel dimensions",t["dimensions"],"distinct nonempty unions",t["unions"],"upper",t["upper"])
    print("all pairs",q["total"],"rejected per step",q["rejected"])
    print("parallel",q["parallel"],"central",q["central"])
    if args.tamper:
        controls(result)
    print("VERIFIED endpoint cover for negation twist in characteristic three")
