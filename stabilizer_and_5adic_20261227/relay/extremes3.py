#!/usr/bin/env python3
"""Finite steps in the all-height F3 obstruction.

Rebuild the diagonal representatives and normalized lowest-order positions.
All other tests are local necessary conditions on residues and valuations.
There is no restriction on the valuation group beyond discreteness.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
import argparse
import json
from local3 import I,check,field_checks,representatives
from pole3 import verify
from descent3 import (ALL,NONZERO,ACT,STEP,DIRECTIONS,sign_classes,extensions,
                      terms,positions,normalize,reason,move)

ROOT=Path(__file__).resolve().parent


def corr(a,b):
    return tuple(sum(a[x]*b[(x+t)%5] for x in I)%3 for t in I)


def row_tests(reps):
    types=Counter()
    first=[]
    double=[]
    for p,mass in reps:
        R=[p[5*i:5*i+5] for i in I]
        C={(i,j):corr(R[i],R[j]) for i in I for j in I if i!=j}
        ix="".join(map(str,p))
        for i,d in product(I,range(1,5)):
            j=(i+d)%5
            c=C[i,j]
            if not all(c):
                types["zero"]+=1
            elif any(c[t]==2 and R[k][x] and R[(k+d)%5][(x+t)%5]
                     for t,k,x in product(I,repeat=3) if k!=i):
                types["extra"]+=1
            else:
                check(len(set(c))==1,"pair correlation varies")
                which=[k for k in (i,j) if len(set(R[k]))==1 and R[k][0]]
                check(which,"no constant nonzero diagonal")
                types["constant"+str(c[0])]+=1
                first.append([ix,i,j,c[0],which])
            # Two disjoint pairs of full lines with the same directed step.
            c2=C[(i+2*d)%5,(i+3*d)%5]
            z=tuple((a+b)%3 for a,b in zip(c,c2))
            if len(set(z))==1 and z[0]:
                fifth=(i+4*d)%5
                counts=[]
                for t in (1,2):
                    q=[k for k in I for x in I if R[k][x] and R[k][(x+t)%5]]
                    check(q!=[fifth],"last line could contain a unique diagonal pair")
                    counts.append([len(q),q.count(fifth)])
                double.append([ix,i,d,z[0],counts])
    check(sum(types.values())==11040 and len(first)==70 and len(double)==144,"row counts")
    return dict(profile=dict(types),one=first,two=double)


def line_through(i,j):
    u=STEP[i][j]
    L=next(k for k in DIRECTIONS if u in k)
    return {i}|{ACT[v][i] for v in L}


def rows_shape(A,B,H):
    # Affine coordinates need not be chosen explicitly.
    for k,L in enumerate(DIRECTIONS):
        if not L.isdisjoint(H):
            continue
        blocks={tuple(sorted([i]+[ACT[u][i] for u in L])) for i in ALL}
        def pieces(X):
            return sorted(len(set(t).intersection(X)) for t in blocks if not set(t).isdisjoint(X))
        a,b=pieces(A),pieces(B)
        if len(b)<len(a):
            a,b=b,a
        if len(a)==1 and len(b)<=2 and min(a+b)>=2 and min(b)+a[0]>=7:
            return a,b
    raise ValueError("no parallel placement")


@lru_cache(None)
def diag_pairs(p):
    return {u:set(v) for u,v in positions(p)}


def lines_filter(p,H):
    # For two/three minimal positions with an extra active diagonal
    # pair, the zero-frequency set of the leading term is a line.
    P=diag_pairs(p)
    for u,L in H.items():
        if len(L) not in (2,3) or P[u].issubset(L):
            continue
        if sum(p[i]*p[ACT[u][i]] for i in L)%3!=1:
            return 1
        line=line_through(L[0],L[1])
        if not set(L).issubset(line):
            return 2
        if (line-set(L))&P[u]:
            return 3
    return 0


def leading(anchored):
    buckets=Counter()
    signs=[]
    non=Counter()
    coarse=[0]*4
    fine=[0]*4
    shapes=Counter()
    for t,n in sign_classes():
        hist=[0]*4
        for A,B in extensions(t):
            H=terms(A,B)
            singles=sum(len(L)==1 for L in H.values())
            hist[min(3,singles)]+=1
            if singles>2:
                continue
            if not singles:
                a,b=rows_shape(A,B,H)
                non[(tuple(a),tuple(b))]+=1
                continue
            a,b=normalize(A,B,H)
            h=terms(a,b)
            unique=sorted((u,L[0]) for u,L in h.items() if len(L)==1)
            for p in anchored:
                j=reason(a,b,unique,p)
                coarse[j]+=1
                if j:
                    continue
                n0=lines_filter(p,h)
                fine[n0]+=1
                if n0:
                    continue
                check(len(a)==1 and len(b) in (1,2),"unresolved leading support")
                shapes[len(a),len(b)]+=1
        signs.append([list(t),n,hist])
        buckets.update({i:j for i,j in enumerate(hist)})
    check(sum(buckets.values())==91138 and buckets[0]==sum(non.values()),"leading coverage")
    check(sum(coarse)==len(anchored)*(buckets[1]+buckets[2]) and sum(fine)==coarse[0],
          "singleton mass")
    return dict(classes=signs,summary=[buckets[i] for i in range(4)],
                separated=[[list(a),list(b),n] for (a,b),n in sorted(non.items())],
                coarse=coarse,fine=fine,final=sorted([a,b,n] for (a,b),n in shapes.items()))


def anchored_profiles(reps):
    # All diagonal tables with a distinguished unique pair 0 -> (0,1).
    from descent3 import transverse
    out=set()
    hist=Counter()
    for p,mass in reps:
        single=[(u,L[0]) for u,L in positions(p) if len(L)==1]
        hist[len(single)]+=1
        for u,i in single:
            for v in transverse(u):
                out.add(tuple(p[j] for j in move(v,u,i)))
    check(len(out)==40 and max(hist)==4,"anchor count")
    return sorted(out)


def peel(anchored):
    # Normalize the two isolated unoriented pairs to start at the same
    # vertex, with the distinguished one pointing to u and the other to v.
    u,v=1,5
    canon=set()
    for p in anchored:
        q={a:next(iter(t)) for a,t in diag_pairs(p).items() if len(t)==1}
        check(q.get(u)==0 and len(q)==4,"distinguished pair")
        other=[(i,ACT[d][i]) for d,i in q.items() if d not in (1,4)]
        check(len(other)==2 and other[0]==other[1][::-1],"second pair")
        i,j=other[0]
        common={i,j}&{0,u}
        check(len(common)==1,"shared endpoint")
        h=next(iter(common))
        b=next(iter({i,j}-{h}))
        g=move(STEP[h][b],STEP[h][u-h],h)
        check(len(set(g))==25,"independent directions")
        canon.add(tuple(p[j] for j in g))
    check(len(canon)==1,"canonical diagonal")
    p=next(iter(canon))
    check((p[0],p[u],p[v])==(2,1,1),"endpoint values")
    P=diag_pairs(p)
    tests=[]
    which=set()
    for d in NONZERO:
        if d in (u,v):
            continue
        s,t=STEP[d][u],STEP[d][v]
        outside=sorted(P[d]-{0,s,t})
        check(outside,"full frequency exception")
        z=(p[s]*p[u]+p[t]*p[v])%3
        if z==1:
            which.add(d)
        tests.append([d,s,t,outside[0],z])
    check(which=={3,15,19,23},"two-point trace")
    trans=[]
    for d in sorted(which):
        s,t=STEP[d][u],STEP[d][v]
        e,f=STEP[t][u],STEP[s][v]
        check(e not in (0,u,v) and f not in (0,u,v),"next step outside anchors")
        check(not {e,f}<=which,"closed progression")
        trans.append([d,e,f])
    return dict(diagonal="".join(map(str,p)),steps=tests,transitions=trans)


def compute():
    field_checks()
    reps=representatives()
    anchored=anchored_profiles(reps)
    return dict(rows=row_tests(reps),leading=leading(anchored),peel=peel(anchored))


def controls(result):
    raw=json.dumps(result)
    for mode in ("one","two","orientation","shape","anchor","outside","transition","duplicate","float","bool","nan"):
        obj=json.loads(raw)
        if mode=="duplicate":
            bad='{"peel": {},'+raw[1:]
        elif mode in ("float","bool","nan"):
            s=dict(float="3.0",bool="true",nan="NaN")[mode]
            bad=raw.replace('"transitions": [[3,','"transitions": [['+s+',',1)
        else:
            if mode in ("one","two"):
                obj["rows"][mode].pop()
            elif mode=="orientation":
                obj["leading"]["classes"][0][0].pop()
            elif mode=="shape":
                obj["leading"]["separated"][0][1].pop()
            elif mode=="anchor":
                obj["peel"]["diagonal"]="0"*25
            elif mode=="outside":
                obj["peel"]["steps"][0][3]+=1
            else:
                obj["peel"]["transitions"].pop()
            bad=json.dumps(obj)
        check(raw!=bad,"bad control setup")
        try:
            verify(bad,result)
        except ValueError as err:
            print("REJECT",mode,err)
        else:
            raise RuntimeError(mode)
    check(corr([1]*5,[2]*5)==(1,)*5 and corr([1]*5,[0]*5)==(0,)*5,"correlation controls")
    check(line_through(0,1)==set(I) and 5 not in line_through(0,1),"line controls")
    p=tuple([1,2]+[0]*23)
    check(lines_filter(p,{1:[0,5]})==0,"retained extra-free pair")
    check(lines_filter(p,{1:[5,10]})==1,"bad two-point trace")
    print("CONTROL nonzero/zero correlations, incidence and two-point trace")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    dst=ROOT/"extremes3.json"
    result=compute()
    if args.generate:
        dst.write_text(json.dumps(result,indent=2)+"\n")
    verify(dst.read_text(),result)
    print("profiles",result["rows"]["profile"],"double",len(result["rows"]["two"]))
    for k in ("summary","coarse","fine","final"):
        print(k,result["leading"][k])
    print("separated",len(result["leading"]["separated"]))
    print("last diagonal",result["peel"]["diagonal"],result["peel"]["transitions"])
    if args.tamper:
        controls(result)
    print("VERIFIED finite reductions for arbitrary pole order over residue field F3")
