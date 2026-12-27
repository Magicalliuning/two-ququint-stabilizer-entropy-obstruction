#!/usr/bin/env python3
"""Simple-pole hyperplane over residue field F3 with two integral rows.

First enumerate row-leading terms, then supports of regular residues,
then the remaining signs. The reduction avoids all uniformizer lifts
beyond the first nonzero coefficient. No bound on ramification is used.
"""
from itertools import combinations, product
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
from math import prod
import argparse
import json
from local3 import I,W,ROOTS,TWIN,MUL,ADD,total,check,field_checks,representatives
from pole3 import verify

ROOT=Path(__file__).resolve().parent


def scales(p):
    # A coordinate rescaling putting every leading horizontal shift in {1,2}.
    return sorted({tuple(tuple(p[5*i+s*k%5] for s in I) for i in I) for k in range(1,5)})


def occupied(row):
    return {i for i,r in enumerate(row) if r}


@lru_cache(None)
def leading_rows(r):
    p=occupied(r)
    o=[]
    for s in I:
        for a,b in [((s,),((s+1)%5,)),((s,),((s+2)%5,)),
                    ((s,),((s+1)%5,(s+2)%5)),((s,(s-1)%5),((s+1)%5,))]:
            if p.issubset(a+b):
                o.append((a,b))
    return o


@lru_cache(None)
def pairs(R,d):
    return tuple((i,s) for i,r in enumerate(R) for s in I if r[s]*r[(s+d)%5])


def classify(R,T,d):
    # T indexes the rows with a simple pole.
    # 'regular': both arrays integral, 'full': leading Fourier support full,
    # (u,c): leading array lies on s=u*i+c and has sum zero.
    E=[(i,s) for i,(a,b) in T.items() for s in a if (s+d)%5 in b]
    if not E:
        return "regular"
    F=pairs(R,d)
    if all(a in E for a in F):
        return "full"
    if len(E)==1:
        return None
    if sum(R[i][s]*R[i][(s+d)%5] for i,s in E)%3!=1:
        return None
    (i,s),(j,t)=E[:2]
    u=(t-s)*pow(j-i,-1,5)%5
    c=(s-u*i)%5
    if any((x-u*r-c)%5 for r,x in E):
        return None
    if any((i,s) not in E and (s-u*i-c)%5==0 for i,s in F):
        return None
    return (u,c)


def partial(R):
    rows=[i for i,r in enumerate(R) if leading_rows(r)]
    for h in (1,2,3):
        for ids in combinations(rows,h):
            for L in product(*(leading_rows(R[i]) for i in ids)):
                T=dict(zip(ids,L))
                a=classify(R,T,1)
                if not a:
                    continue
                b=classify(R,T,2)
                if b:
                    yield T,a,b


def powerset(t):
    a=sorted(t)
    for v in product((0,1),repeat=len(a)):
        yield {q for q,h in zip(a,v) if h}


def delta(R,T,d,L):
    # Candidate positions of the common shifted reverse row.
    if type(L)!=tuple:
        return [None]
    u,c=L
    V={j for j in I if j!=c and all((j+u*i)%5 in b or (j+u*i+d)%5 in a
                                       for i,(a,b) in T.items())}
    q={(s-u*i)%5 for i,s in pairs(R,d) if i not in T}
    if not q.issubset(V):
        return []
    opts=[]
    for H in powerset(V-q):
        G=q|H
        if not G:
            continue
        if any((s-u*i)%5 in G and (s-d-u*i)%5 in G and not R[i][s]
               for i in I if i not in T for s in I):
            continue
        opts.append(G)
    return opts


def classes(r,T):
    p=occupied(r)
    if T is None:
        # Supports in a regular block intersect exactly on the nonzero diagonal.
        empty=sorted(set(I)-p)
        for k in product(range(3),repeat=len(empty)):
            yield p|{j for j,n in zip(empty,k) if n==1},p|{j for j,n in zip(empty,k) if n==2},set(),set()
    else:
        # Units and entries of exact order one are disjoint on each side.
        a,b=map(set,T)
        empty=set(I)-a-b
        for x in powerset(empty):
            for y in powerset(empty):
                yield a,b,x|(p&b),y|(p&a)


def reverse(C,d,reg):
    a,b,x,y=C
    if reg:
        return {s for s in I if (s+d)%5 in a and s in b}
    return {s for s in I if ((s+d)%5 in a and s in y) or ((s+d)%5 in x and s in b)}


def expected(i,L,X):
    if L=="regular":
        return None
    if L=="full":
        return frozenset()
    return frozenset((s+L[0]*i)%5 for s in X)


@lru_cache(None)
def site(r,T,first,second):
    return [C for C in classes(r,T) if (first is None or reverse(C,1,T is None)==first)
            and (second is None or reverse(C,2,T is None)==second)]


def signs(C,r,reg):
    def vec(h,k):
        t=[0]*5
        for i in sorted(k):
            t[i]=next(h)
        return t
    n=sum(map(len,C))
    # Overall minus on both factors preserves every product.
    for q in product((1,2),repeat=max(0,n-1)):
        it=iter((1,)+q)
        A,B,U,V=(vec(it,j) for j in C)
        diag=tuple((A[i]*B[i] if reg else A[i]*V[i]+U[i]*B[i])%3 for i in I)
        if diag==r:
            yield A,B,U,V


def sequence(Q,d,reg):
    A,B,U,V=Q
    def value(i,j):
        return (A[i]*B[j] if reg else A[i]*V[j]+U[i]*B[j])%3
    f=tuple(value(i,(i+d)%5) for i in I)
    g=tuple(value((i+d)%5,i) for i in I)
    return f,g


def val(F):
    return total(MUL[a][W[i]] for i,a in enumerate(F))


@lru_cache(None)
def pure_pairs():
    out=[]
    for f,g in product(list(product(range(3),repeat=5)),repeat=2):
        if all(sum(f[i]*g[(i+d)%5] for i in I)%3==2*(d==0) for d in I):
            out.append((f,g))
    check(len(out)==160,"pure pairs")
    return out


def vertical(z,t):
    return total(ROOTS[t*i%5][a] for i,a in enumerate(z))


def match(P):
    ct=[0]*7
    for f,g in pure_pairs():
        opts=[P[i].get((f[i],g[i])) for i in I]
        if not all(opts):
            continue
        ct[0]+=1
        ct[1]+=prod(map(len,opts))
        for A,B,C,D,E in product(*opts):
            a=ADD[ADD[ADD[A[0]][B[0]]][ADD[C[0]][D[0]]]][E[0]]
            b=ADD[ADD[ADD[A[1]][B[1]]][ADD[C[1]][D[1]]]][E[1]]
            if TWIN[a]!=b:
                continue
            ct[2]+=1
            x,y=zip(A,B,C,D,E)
            for t in range(1,5):
                if TWIN[vertical(x,t)]!=vertical(y,t):
                    break
                ct[2+t]+=1
    return ct


def regular(R,T,a,b,L):
    # For this d no order -1 entry occurs, in either orientation.
    d=1 if a=="regular" else 2
    P=[]
    for i in I:
        H=defaultdict(set)
        for C in L[i]:
            for sign in signs(C,R[i],i not in T):
                f,g=sequence(sign,d,i not in T)
                H[sum(f)%3,sum(g)%3].add((val(f),val(g)))
        P.append(H)
    ct=match(P)
    check(ct[-1]==0,"regular step survived")
    return ct


def both(R,T,a,b,L):
    check(type(a)==tuple and b=="full","unexpected two-step form")
    rows=[]
    for i in I:
        q=set()
        for C in L[i]:
            for sig in signs(C,R[i],i not in T):
                A,B,_,_=sig
                _,g=sequence(sig,1,i not in T)
                j=(a[0]*i+a[1])%5
                sums=[sum(A[s]*B[(s+d)%5] for s in I)%3 if i in T else 0 for d in (1,2)]
                q.add((g[j:]+g[:j],*sums))
        rows.append(q)
    ct=[0]*4
    for tbl in product(*rows):
        ct[0]+=1
        rev,f1,f2=zip(*tbl)
        if len(set(rev))!=1:
            continue
        ct[1]+=1
        if sum(f1)%3:
            continue
        ct[2]+=1
        if sum(f2)%3:
            ct[3]+=1
    check(ct[-1]==0,"paired steps survived")
    return ct


def compute():
    field_checks()
    n=[0]*6
    records=[]
    A=[0]*7
    B=[0]*4
    for p,mass in representatives():
        for R in scales(p):
            n[0]+=1
            for T,a,b in partial(R):
                n[1]+=1
                X=delta(R,T,1,a)
                Y=delta(R,T,2,b)
                if not X or not Y:
                    continue
                n[2]+=1
                for U,V in product(X,Y):
                    n[3]+=1
                    L=[site(R[i],T.get(i),expected(i,a,U),expected(i,b,V)) for i in I]
                    if not all(L):
                        continue
                    if "regular" in (a,b):
                        n[4]+=1
                        ct=regular(R,T,a,b,L)
                        A=[x+y for x,y in zip(A,ct)]
                    else:
                        n[5]+=1
                        ct=both(R,T,a,b,L)
                        B=[x+y for x,y in zip(B,ct)]
                    records.append(dict(diagonal=["".join(map(str,r)) for r in R],
                         leading=[[i,*t] for i,t in T.items()],layers=[a,b],
                         reverse=[sorted(w) if w is not None else None for w in (U,V)],
                         lengths=list(map(len,L)),counts=ct))
    check(n[-2:]==[32,2],"terminal count")
    return json.loads(json.dumps(dict(stages=n,regular=A,both=B,records=records)))


def tamper(result):
    raw=json.dumps(result)
    for mode in ("anchor","step","regular","both","omit","duplicate","float","bool","nan"):
        q=json.loads(raw)
        if mode=="duplicate":
            bad='{"stages": [],'+raw[1:]
        elif mode in ("float","bool","nan"):
            s=dict(float="0.0",bool="false",nan="NaN")[mode]
            bad=raw.replace('"regular": [','"regular": ['+s+', ',1)
        else:
            if mode=="anchor":
                q["records"][0]["leading"].pop()
            elif mode=="step":
                q["records"][0]["layers"].reverse()
            elif mode in ("regular","both"):
                q[mode][-1]=1
            else:
                q["records"].pop()
            bad=json.dumps(q)
        check(bad!=raw,"bad setup")
        try:
            verify(bad,result)
        except ValueError as reason:
            print("REJECT",mode,reason)
        else:
            raise RuntimeError(mode)
    for j in I:
        spike=[{(0,0):{(0,0)}} for i in I]
        spike[j]={(1,2):{(1,2)}}
        check(match(spike)==[1]*7,"synthetic spike")
        spike[j]={(1,2):{(1,1)}}
        check(match(spike)==[1,1,0,0,0,0,0],"negative spike")
    print("CONTROL five positive and five negative shifted spikes")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    dst=ROOT/"block3.json"
    result=compute()
    if args.generate:
        dst.write_text(json.dumps(result,indent=2)+"\n")
    verify(dst.read_text(),result)
    for k in ("stages","regular","both"):
        print(k,result[k])
    if args.tamper:
        tamper(result)
    print("VERIFIED five-block simple-pole exclusion with two integral rows")
