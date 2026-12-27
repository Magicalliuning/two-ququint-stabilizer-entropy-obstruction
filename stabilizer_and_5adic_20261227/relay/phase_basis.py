#!/usr/bin/env python3
"""Quadratic phase invariants on every 14-point subset of F5^2.

For degree k, two monomials of length k with equal first and second
position moments modulo 5 give one integral exponent relation. Check the
index of the lattice spanned by all such relations, not just its rank.
"""
from collections import Counter,defaultdict
from itertools import combinations,combinations_with_replacement
from math import comb,prod
from pathlib import Path
import argparse
import json
import sys
from pole3 import verify
from local3 import check

ROOT=Path(__file__).resolve().parent
G=range(25)
F=range(5)
DIM=14
FULL=5**5
ALL=(1<<25)-1
COORD=list((i//5,i%5) for i in G)
V=[(x,y,x*x%5,x*y%5,y*y%5) for x,y in COORD]


def permutation(fn):
    table=[(a%5)*5+b%5 for a,b in (fn(x,y) for x,y in COORD)]
    check(sorted(table)==list(G),"point permutation")
    result=[]
    for row in F:
        q=[1<<table[row*5+s] for s in F]
        result.append([sum(q[s] for s in F if (mask>>s)&1) for mask in range(32)])
    return result


def cover(verbose=False):
    gen=[permutation(m) for m in (
        lambda x,y:(x+1,y),lambda x,y:(y,x),
        lambda x,y:(2*x,y),lambda x,y:(x+y,y))]
    seen=bytearray(1<<25)
    data=[]
    for holes in combinations(G,25-DIM):
        start=ALL^sum(1<<x for x in holes)
        if seen[start]:
            continue
        seen[start]=1
        acc=[start]
        for z in acc:
            for a,b,c,d,e in gen:
                v=a[z&31]|b[(z>>5)&31]|c[(z>>10)&31]|d[(z>>15)&31]|e[z>>20]
                if not seen[v]:
                    seen[v]=1
                    acc.append(v)
        data.append((tuple(i for i in G if (start>>i)&1),len(acc)))
        if verbose and len(data)%100==0:
            print("orbit",len(data),file=sys.stderr,flush=True)
    check(sum(n for _,n in data)==seen.count(1)==comb(25,DIM),"all subsets")
    return data


def moment(t):
    return tuple(sum(v)%5 for v in zip(*(V[i] for i in t)))


def relations(k):
    table=defaultdict(list)
    for t in combinations_with_replacement(G,k):
        table[moment(t)].append(t)
    out=[]
    # For any support we want a star inside each restricted class, hence
    # retain all tuples here and choose the first available one later.
    for group in table.values():
        if len(group)>1:
            out.append([(sum(1<<i for i in set(t)),t) for t in group])
    return out


def generator_rows(groups,s):
    mask=sum(1<<i for i in s)
    pos={a:i for i,a in enumerate(s)}
    for group in groups:
        base=None
        for u,t in group:
            if u&mask!=u:
                continue
            if base is None:
                base=t
                continue
            v=[0]*DIM
            for i,j in zip(t,base):
                v[pos[i]]+=1
                v[pos[j]]-=1
            check(sum(v)==0,"zero weight")
            yield v[:-1]


def add_row(H,r):
    # Integral elementary row operations, Euclidean elimination at
    # successive pivots. Zero row deleted only after all entries vanish.
    for j in range(len(H)):
        if not r[j]:
            continue
        if H[j] is None:
            H[j]=r if r[j]>0 else [-a for a in r]
            return True
        a=H[j]
        dirty=False
        while r[j]:
            q=r[j]//a[j]
            r=[x-q*y for x,y in zip(r,a)]
            if r[j]:
                a,r=r,a
                dirty=True
        if dirty:
            H[j]=a
    check(not any(r),"zero remainder")
    return False


def hnf(H):
    # Back reduction for a canonical certificate.
    for j,row in enumerate(H):
        if row is None:
            continue
        check(row[j]>0 and not any(row[:j]),"pivot")
        for i in range(j):
            if H[i] is not None:
                q=H[i][j]//row[j]
                H[i]=[a-q*b for a,b in zip(H[i],row)]
                check(0<=H[i][j]<row[j],"reduced column")
    return H


def index(H):
    if any(a is None for a in H):
        return 0
    d=prod(v[j] for j,v in enumerate(H))
    check(d%FULL==0,"index multiple")
    return d


def rank_check(s):
    # Rank of evaluations [1,x,y,x^2,xy,y^2] on s over F5.
    A=[[1,*V[i]] for i in s]
    for j in range(6):
        k=next((k for k in range(j,len(s)) if A[k][j]),None)
        check(k is not None,"conic span")
        A[j],A[k]=A[k],A[j]
        c=pow(A[j][j],-1,5)
        for i in range(j+1,len(s)):
            a=A[i][j]*c
            A[i]=[(x-a*y)%5 for x,y in zip(A[i],A[j])]


def inspect(s,groups):
    rank_check(s)
    H=[None]*(DIM-1)
    seq=[]
    for k in range(3,6):
        n=0
        if k==5:
            # Always available even with holes; no other degree-5
            # relations are needed if these suffice.
            rows=([5*int(i==j) for j in range(DIM-1)] for i in range(DIM-1))
        else:
            rows=generator_rows(groups[k],s)
        for row in rows:
            n+=1
            add_row(H,row)
            if n%8==0 and index(H)==FULL:
                break
        hnf(H)
        d=index(H)
        seq.append([k,n,sum(a is not None for a in H),d])
        if d==FULL:
            break
    return seq,H


def compute(verbose=False):
    orbits=cover(verbose)
    groups={k:relations(k) for k in (3,4)}
    rows=[]
    counts=Counter()
    weighted=Counter()
    for j,(s,size) in enumerate(orbits):
        seq,H=inspect(s,groups)
        k=seq[-1][0] if seq[-1][-1]==FULL else 0
        counts[k]+=1
        weighted[k]+=size
        rows.append([list(s),size,seq,H])
        if verbose and (j%100==0 or not k):
            print("support",j,seq,file=sys.stderr,flush=True)
    return dict(size=DIM,subsets=comb(25,DIM),target=FULL,
                histogram=sorted([i,n,weighted[i]] for i,n in counts.items()),
                orbits=sorted([a,b] for a,b in Counter(n for _,n in orbits).items()),
                rows=rows)


def tamper(c):
    raw=json.dumps(c)
    for key in ("duplicate","decimal","nan","boolean","size","target","mass","histogram",
                "orbit","support","pivot","index","stage","omit"):
        q=json.loads(raw)
        if key=="duplicate":
            bad='{"rows":[],'+raw[1:]
        elif key in ("decimal","nan","boolean"):
            bad=raw.replace('"size": 14','"size": '+{"decimal":"14.0","nan":"NaN","boolean":"true"}[key],1)
        else:
            if key=="size":q["size"]+=1
            if key=="target":q["target"]-=1
            if key=="mass":q["subsets"]+=1
            if key=="histogram":q["histogram"][0][1]+=1
            if key=="orbit":q["orbits"].pop()
            if key=="support":q["rows"][0][0][1]^=1
            if key=="pivot":q["rows"][1][3][0][0]+=1
            if key=="index":q["rows"][0][2][-1][-1]+=1
            if key=="stage":q["rows"][0][2][0][1]-=1
            if key=="omit":q["rows"].pop()
            bad=json.dumps(q)
        check(bad!=raw,"tamper setup")
        try:
            verify(bad,c)
        except ValueError as err:
            print("REJECT",key,err)
        else:
            raise RuntimeError(key)
    # A sublattice of full rational rank and strictly larger index has
    # to be distinguished even when the real nullspace is unchanged.
    t=[[1 if i==j else 0 for i in range(13)] for j in range(13)]
    t[0][0]=2*FULL
    check(index(t)==2*FULL,"negative index control")
    add_row(t,[3*FULL]+[0]*12)
    check(index(t)==FULL,"positive gcd control")
    print("CONTROL equal rank, index 6250 then 3125")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    cli.add_argument("--verbose",action="store_true")
    args=cli.parse_args()
    dest=ROOT/"phase_basis.json"
    result=compute(args.verbose)
    if args.generate:
        dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
    verify(dest.read_text(),result)
    print("subsets",result["subsets"],"classes",len(result["rows"]),"orbit sizes",result["orbits"])
    print("lattice index",result["target"],"levels",result["histogram"])
    if args.tamper:
        tamper(result)
    print("VERIFIED integer lattice indices of balanced monomials")
