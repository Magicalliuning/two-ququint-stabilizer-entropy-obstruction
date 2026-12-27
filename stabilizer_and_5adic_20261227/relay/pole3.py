#!/usr/bin/env python3
"""Necessary conditions for a simple pole over residue field F3.

The only dependencies are local3's F81 arithmetic and affine diagonal
representatives. Everything else is reconstructed, without reading its JSON.
"""
from itertools import product, combinations
from collections import Counter, defaultdict
from pathlib import Path
import argparse
import json
from local3 import ADD, MUL, ROOTS, W, I, E, total, check, field_checks, representatives

ROOT=Path(__file__).resolve().parent
EMPTY=bytes(5)
NEG=bytes([0,2,1])+bytes(253)


def in_line(f):
    return total(MUL[q][W[s]] for s,q in enumerate(f))


def patterns():
    # Each site is vacant, belongs to x with sign 1,-1, or to y with sign 1,-1.
    tab=defaultdict(set)
    for r in product(range(5),repeat=5):
        x=[0 if a>2 else a for a in r]
        y=[0 if a<3 else a-2 for a in r]
        f=bytes(x[i]*y[(i+1)%5]%3 for i in I)
        g=bytes(y[i]*x[(i+1)%5]%3 for i in I)
        tab[f].add(g)
    check(len(tab)==31 and all(t.count(0)>=3 for t in tab),"line patterns")
    return tab


def low(tab):
    # At most two nonzero Fourier coefficients over the five parallel lines.
    h={in_line(f):f for f in tab}
    check(len(h)==len(tab),"injection")
    all_f=set()
    for j in (1,2):
        for indices in combinations(I,j):
            if j==1:
                u=indices[0]
                for a in range(1,81):
                    q=tuple(ROOTS[u*i%5][a] for i in I)
                    if all(z in h for z in q):
                        all_f.add(tuple(h[z] for z in q))
            else:
                u,v=indices
                for a in range(1,81):
                    A=[ROOTS[u*i%5][a] for i in I]
                    for b in range(1,81):
                        q=tuple(ADD[x][ROOTS[v*i%5][b]] for i,x in enumerate(A))
                        if all(z in h for z in q):
                            all_f.add(tuple(h[z] for z in q))
    return all_f


def shift(row,i):
    return row[i:]+row[:i]


def moves(f):
    yield f[1:]+f[:1]
    yield tuple(f[i*2%5] for i in I)
    yield tuple(shift(w,1) for w in f)
    yield tuple(shift(w,i) for i,w in enumerate(f))
    yield tuple(w.translate(NEG) for w in f)


def frequencies(f):
    m=[in_line(line) for line in f]
    return [t for t in I if total(ROOTS[t*i%5][u] for i,u in enumerate(m))]


def exceptional(f,tab):
    # f has a nonconstant sequence of row sums. The reverse array must
    # have constant row sums, by irreducibility of Phi_5 in characteristic 3.
    check(len({sum(t)%3 for t in f})>1,"nonconstant row sums")
    fr=frequencies(f)
    check(fr==[0,2],"exceptional frequencies")
    counts=[0,0,0]
    for value in range(3):
        rows=[[row for row in tab[line] if sum(row)%3==value] for line in f]
        for g in product(*rows):
            if g==(EMPTY,)*5:
                continue
            counts[0]+=1
            m=[in_line(line) for line in g]
            if total(m):
                continue
            counts[1]+=1
            if not total(ROOTS[2*i%5][u] for i,u in enumerate(m)):
                counts[2]+=1
    check(counts[0]>0 and counts[-1]==0,"nonzero reverse exceptional partner")
    return counts


def two_sided():
    tab=patterns()
    src=low(tab)
    size=len(src)
    records=[]
    exc=0
    while src:
        f=src.pop()
        orbit={f}
        todo=[f]
        while todo:
            for g in moves(todo.pop()):
                if g not in orbit:
                    check(g in src,"orbit closure")
                    src.remove(g)
                    orbit.add(g)
                    todo.append(g)
        f=min(orbit)
        s=["".join(map(str,t)) for t in f]
        if len(set(f))==1:
            check(len(frequencies(f))==1 and frequencies(f)==[0],"uniform low shape")
            tail=[]
        else:
            tail=exceptional(f,tab)
            exc+=1
        records.append([s,len(orbit),frequencies(f),tail])
    check(size==650 and len(records)==4 and exc==1,"low frequency orbits")
    return dict(rows=len(tab),low=size,shapes=sorted(records))


POINTS=list(product(I,repeat=2))


def idx(a,b):
    return 5*(a%5)+b%5


ACT=[[idx(i+a,j+b) for i,j in POINTS] for a,b in POINTS]
STEP=[[idx(a-i,b-j) for a,b in POINTS] for i,j in POINTS]
DIRECTIONS=[{idx(a*t,b*t) for t in (1,2,3,4)} for a,b in [(1,0)]+[(i,1) for i in I]]


def flags(A,B):
    return {STEP[i][j] for i in A for j in B}


def color(P):
    # Restrict a putative leading pair to the nonzero diagonal positions.
    # Interchanging x,y lets the first position have color A.
    def rec(A,B,F,R):
        t=len(A)+len(B)
        if t==len(P):
            if B:
                yield A,B
            return
        z=(P[t],)
        a=F|flags(z,B)
        b=R|flags(B,z)
        if a.isdisjoint(b):
            yield from rec(A+z,B,a,b)
        a=F|flags(A,z)
        b=R|flags(z,A)
        if a.isdisjoint(b):
            yield from rec(A,B+z,a,b)
    yield from rec(P[:1],(),set(),set())
    # Monochromatic P. Choose one of the other endpoint's leading positions.
    for j in range(25):
        if j not in P and flags(P,(j,)).isdisjoint(flags((j,),P)):
            yield P,(j,)


def extend(A,B):
    free=[i for i in range(25) if i not in A and i not in B]
    def rec(A,B,F,R,t):
        if t==len(free):
            yield A,B
            return
        z=(free[t],)
        yield from rec(A,B,F,R,t+1)
        a=F|flags(z,B)
        b=R|flags(B,z)
        if a.isdisjoint(b):
            yield from rec(A+z,B,a,b,t+1)
        a=F|flags(A,z)
        b=R|flags(z,A)
        if a.isdisjoint(b):
            yield from rec(A,B+z,a,b,t+1)
    yield from rec(A,B,flags(A,B),flags(B,A),0)


def terminal(P,A,B):
    # If a direction has no leading coefficient, the associated
    # hyperplane is integral for pole order 1.
    n=Counter(STEP[i][j] for i in A for j in B)
    for t,L in enumerate(DIRECTIONS):
        if L.isdisjoint(n):
            return ["integral",t]
    # A unique leading summand makes the valuation uniform in modulation.
    for u,m in sorted(n.items()):
        if m==1:
            for i in P:
                j=ACT[u][i]
                if j in P and (i not in A or j not in B):
                    return ["uniform",u,i,j]
    return None


def one_sided():
    supports=sorted({tuple(i for i,a in enumerate(p) if a) for p,n in representatives()})
    check(len(supports)==551 and min(map(len,supports))==10,"diagonal occupancy")
    out=[]
    counts=Counter()
    for P in supports:
        for a,b in color(P):
            terms=[]
            for A,B in extend(a,b):
                t=terminal(P,A,B)
                check(t is not None,"unresolved simple pole")
                counts[len(P),t[0]]+=1
                terms.append([sorted(A),sorted(B),t])
            out.append([list(P),list(a),list(b),terms])
    check(len(out)==40 and sum(counts.values())==192,"terminal counts")
    return dict(supports=len(supports),sizes=sorted([k,n] for k,n in Counter(map(len,supports)).items()),
                starts=len(out),terminals=sorted([m,t,n] for (m,t),n in counts.items()),states=out)


def compute():
    field_checks()
    return dict(two=two_sided(),one=one_sided())


def strict_pairs(items):
    h={}
    for k,v in items:
        check(k not in h,"duplicate")
        h[k]=v
    return h


def reject(_):
    raise ValueError("noninteger")


def verify(raw,ref):
    cert=json.loads(raw,object_pairs_hook=strict_pairs,parse_float=reject,parse_constant=reject)
    check(json.dumps(cert,sort_keys=True)==json.dumps(ref,sort_keys=True),"certificate mismatch")


def tamper(result):
    raw=json.dumps(result)
    for mode in ("duplicate","float","bool","nan","line","orbit","label","gap","omit"):
        q=json.loads(raw)
        if mode=="duplicate":
            bad='{"two": {},'+raw[1:]
        elif mode=="float":
            bad=raw.replace('"low": 650','"low": 650.0',1)
        elif mode=="bool":
            bad=raw.replace('"low": 650','"low": true',1)
        elif mode=="nan":
            bad=raw.replace('"low": 650','"low": NaN',1)
        else:
            if mode=="line":
                q["two"]["shapes"][0][0][1]="00000"
            elif mode=="orbit":
                q["two"]["shapes"][0][1]+=1
            elif mode=="label":
                q["one"]["states"][0][3][0][2][1]+=1
            elif mode=="gap":
                q["one"]["sizes"][0][0]=9
            else:
                q["one"]["states"].pop()
            bad=json.dumps(q)
        check(bad!=raw,"bad test setup")
        try:
            verify(bad,result)
        except ValueError as err:
            print("REJECT",mode,err)
        else:
            raise RuntimeError(mode)
    # A positive example for the uniform-shift filter alone. All six
    # directions have a shift, and P contains no adjacent occupied pair.
    B=(1,2,5,6,7,8,9)
    check(terminal((0,),(0,),B) is None,"control cannot survive")
    check(terminal((0,1,2),(0,),B)[0]=="uniform","uniform counterexample")
    check(terminal((0,),(0,),(1,))[0]=="integral","integral control")
    print("CONTROL synthetic survivor and two different terminal witnesses")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    dest=ROOT/"pole3.json"
    result=compute()
    if args.generate:
        dest.write_text(json.dumps(result,indent=2)+"\n")
    verify(dest.read_text(),result)
    print("two-sided",result["two"])
    print("one-sided",{k:v for k,v in result["one"].items() if k!="states"})
    if args.tamper:
        tamper(result)
    print("VERIFIED first-pole restrictions over residue field F3")
