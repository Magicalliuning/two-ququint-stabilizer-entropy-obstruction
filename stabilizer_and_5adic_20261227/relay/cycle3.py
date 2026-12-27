#!/usr/bin/env python3
"""Frobenius acting by a 5-cycle, with or without transposition.

An explicit self-dual normal basis removes the fifth-degree field from
each pair of Fourier readings. It does not preserve matrix rank. The
rank-one catalogue is therefore formed before convolution is removed.
"""
from collections import Counter,defaultdict
from itertools import product
from pathlib import Path
import argparse
import json
import sys
from local3 import (I,F,W,ADD,MUL,ETA,total,check,field_checks,translations,
                    check_diag,marks_to_array,line_map,move,combine,last_lookup)
from pole3 import verify
from transpose_lift import combine as combine_herm,pure_hermitian,lookup
from negation_lift import J,CODE,CUBE

ROOT=Path(__file__).resolve().parent
R=range(243)
D=(1,-1,2,-2)
DIG=[tuple((x//3**i)%3 for i in I) for x in R]
EXT=[[ADD[a][MUL[ETA][b]] for b in F] for a in F]


def enc(t):
    return sum(3**i*(x%3) for i,x in enumerate(t))


def rem(p,q):
    t=list(p)
    for i in range(len(t)-1,len(q)-2,-1):
        a=t[i]
        for k,x in enumerate(q):
            j=i-len(q)+1+k
            t[j]=(t[j]-a*x)%3
    return t[:len(q)-1]


def find_poly():
    small=[x+(1,) for size in (1,2) for x in product(F,repeat=size)]
    for row in product(F,repeat=5):
        p=row+(1,)
        if all(any(rem(p,q)) for q in small):
            return p
    raise ValueError("no quintic")


class Field:
    def __init__(self):
        p=find_poly()
        self.p=p
        def mul(x,y):
            h=[0]*9
            for i,a in enumerate(x):
                for j,b in enumerate(y):
                    h[i+j]+=a*b
            return enc(rem(h,p))
        self.add=[bytes(enc(a+b for a,b in zip(x,y)) for y in DIG) for x in DIG]
        self.mul=[bytes(mul(x,y) for y in DIG) for x in DIG]
        self.neg=self.mul[2]
        self.cube=bytes(self.mul[x][self.mul[x][x]] for x in R)
        self.orbits=[]
        self.trace=[]
        for x in R:
            v=[x]
            for _ in range(4):
                v.append(self.cube[v[-1]])
            check(self.cube[v[-1]]==x,"Frobenius order")
            self.orbits.append(bytes(v))
            self.trace.append(self.sum5(v))
        check(set(self.trace)=={0,1,2},"trace image")
        check(all(len(set(self.mul[x]))==243 for x in range(1,243)),"field inverses")
        delta=next(x for x in R if self.trace[x]==1 and
                   [self.trace[self.mul[x][y]] for y in self.orbits[x]]==[1,0,0,0,0])
        self.delta=delta
        self.e=self.orbits[delta]
        # For z=sum_j q_j e_{-j}, z^(3^s)=sum_j q_j e_{s-j}.
        self.norm=[bytes(self.trace[self.mul[x][self.e[-j%5]]] for j in I) for x in R]
        check(len(set(self.norm))==243,"normal basis invertible")
        for x in R:
            for s in I:
                y=self.sum5(self.mul[self.norm[x][j]][self.e[(s-j)%5]] for j in I)
                check(y==self.orbits[x][s],"normal reconstruction")
        check(all(self.sum5(self.mul[self.e[i]][self.e[(i+s)%5]] for i in I)==int(s==0)
                  for s in I),"delta autocorrelation")
        self.index={c:i for i,c in enumerate(self.norm)}
        self.ext_inv={EXT[a][b]:(a,b) for a,b in product(F,repeat=2)}
        check(set(self.ext_inv)==set(J),"quadratic constants")
        # In the field D[eta], eta^2=-1, cubing negates eta. Its fifth
        # power as an automorphism is conjugation over D.
        check(all(self.mul[x][x]!=2 for x in R),"quadratic extension")

    def sum5(self,v):
        a=0
        for x in v:
            a=self.add[a][x]
        return a

    def product9(self,x,y):
        a,b=x
        c,d=y
        m=self.mul
        return (self.add[m[a][c]][self.neg[m[b][d]]],self.add[m[a][d]][m[b][c]])

    def to9(self,coeff):
        data=[self.ext_inv[x] for x in coeff]
        return tuple(self.index[bytes(d[j] for d in data)] for j in (0,1))

    def norm9(self,z):
        return bytes(EXT[a][b] for a,b in zip(self.norm[z[0]],self.norm[z[1]]))

    def tau(self,y,d):
        return self.orbits[y[0]][d%5],self.orbits[y[1]][d%5]


def reps():
    gen=[line_map(2,0,1),line_map(1,1,1)]
    remaining=set(product((0,5),(0,5),range(10),range(10),range(10),range(10)))
    check(len(remaining)==40000,"translation quotient")
    out=[]
    while remaining:
        b=remaining.pop()
        seen={b}
        todo=[b]
        for key in todo:
            for g in gen:
                h=move(key,g)
                if h not in seen:
                    check(h in remaining,"orbit overlap")
                    remaining.remove(h)
                    seen.add(h)
                    todo.append(h)
        p=marks_to_array(min(seen))
        check_diag(p)
        out.append((p,25*len(seen)))
    check(len(set(p for p,n in out))==len(out) and sum(n for p,n in out)==10**6,"mass")
    return sorted(out)


def amp(z,d,k):
    return total(MUL[x][W[(s+3*d)*k%5]] for s,x in enumerate(z))


def ordinary(B):
    yield bytes(5),[bytes(5)]*4
    for x in range(1,243):
        if x>B.neg[x]:
            continue
        for y in range(1,243):
            p=B.norm[B.mul[x][y]]
            a=[B.norm[B.mul[x][B.orbits[y][d%5]]] for d in D]
            yield p,a


def hermitian(B):
    yield bytes(5),[bytes(5)]*4
    for s in I:
        for t in product(J,repeat=4-s):
            coeff=bytes(s)+bytes((1,))+bytes(t)
            x=B.to9(coeff)
            check(B.norm9(x)==coeff,"extension basis")
            for scale in (1,2):
                y=B.mul[scale][x[0]],B.neg[B.mul[scale][x[1]]]
                p=B.norm9(B.product9(x,y))
                check(set(p)<={0,1,2},"norm in degree five")
                a=[B.norm9(B.product9(x,B.tau(y,d))) for d in D]
                for j in (0,2):
                    check(all(a[j+1][(i+D[j])%5]==CUBE[a[j][i]] for i in I),"Hermitian coefficients")
                yield p,a


def catalog(B,transposed):
    rows=defaultdict(lambda:defaultdict(list))
    seen=set()
    for p,a in (hermitian(B) if transposed else ordinary(B)):
        key=(p,*a)
        check(key not in seen,"catalog duplicate")
        seen.add(key)
        if transposed:
            code=CODE[total(a[0])]+9*CODE[total(a[2])]
            f=tuple(amp(a[j],D[j],k) for j in (0,2) for k in (1,2))
        else:
            code=sum(3**j*total(r) for j,r in enumerate(a))
            f=tuple(amp(r,d,1) for r,d in zip(a,D))
        rows[p][code].append(f)
    check(len(rows)==243 and len(seen)==(14763 if transposed else 29283),"catalog count")
    check(len(rows[bytes(5)])==1 and len(rows[bytes(5)][0])==1,"zero block is unique")
    return {p:{c:tuple(v) for c,v in d.items()} for p,d in rows.items()}


def compute(transposed,verbose=False):
    field_checks()
    B=Field()
    data=reps()
    rows=catalog(B,transposed)
    if transposed:
        opts,masks=pure_hermitian()
        fn=combine_herm
    else:
        opts,masks=translations()
        fn=combine
    records=[]
    for i,(p,n) in enumerate(data):
        c=fn(p,opts,masks,rows)
        if verbose and (i%50==0 or c[-1]):
            print("row",i,c,flush=True,file=sys.stderr)
        records.append([list(p),n,c])
    last_lookup.cache_clear()
    lookup.cache_clear()
    totals=[sum(c[i] for p,n,c in records) for i in range(6)]
    return dict(type="transpose" if transposed else "ordinary",
                poly=list(B.p),delta=B.delta,cycle=list(B.e),
                orbits=sorted([s,m] for s,m in Counter(n for p,n in data).items()),
                catalog=sum(len(r) for a in rows.values() for r in a.values()),
                profiles=len(opts),total=totals,rows=records)


def controls(c):
    raw=json.dumps(c)
    for key in ("duplicate","float","bool","nan","poly","delta","orbit","mode","mass",
                "catalog","profiles","record","count","last","omit"):
        q=json.loads(raw)
        if key=="duplicate":
            bad='{"poly":[],'+raw[1:]
        elif key in ("float","bool","nan"):
            s=str(c["delta"])
            bad=raw.replace('"delta": '+s,'"delta": '+{"float":s+".0","bool":"true","nan":"NaN"}[key],1)
        else:
            if key=="poly":q["poly"][0]^=1
            if key=="delta":q["cycle"][0]+=1
            if key=="orbit":q["orbits"].pop()
            if key=="mode":q["type"]="wrong"
            if key=="mass":q["rows"][1][1]+=1
            if key=="catalog":q["catalog"]+=1
            if key=="profiles":q["profiles"]-=1
            if key=="record":q["rows"][1][0][4]^=1
            if key=="count":q["rows"][-1][2][-1]+=1
            if key=="last":q["total"][-1]+=1
            if key=="omit":q["rows"].pop()
            bad=json.dumps(q)
        check(raw!=bad,"tamper setup")
        try:
            verify(bad,c)
        except ValueError as err:
            print("REJECT",key,err)
        else:
            raise RuntimeError(key)
    from local3 import lift as ordinary_lift
    from transpose_lift import lift as hermitian_lift
    fn=ordinary_lift if c["type"]=="ordinary" else hermitian_lift
    for i in I:
        t=[((0,0,0,0),) for _ in I]
        t[i]=((1,2,1,2),)
        n=[0]*6
        fn(t,n)
        check(n==[0,1,1,1,1,1],"positive spike")
        t[i]=((1,2,1,1),)
        n=[0]*6
        fn(t,n)
        check(n==[0,1,1,1,0,0],"negative spike")
    print("CONTROL five compatible and five incompatible spikes")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    cli.add_argument("--verbose",action="store_true")
    cli.add_argument("--transpose",action="store_true")
    args=cli.parse_args()
    dest=ROOT/("cycle3_transpose.json" if args.transpose else "cycle3.json")
    result=compute(args.transpose,args.verbose)
    if args.generate:
        dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
    verify(dest.read_text(),result)
    print("mode",result["type"],"polynomial",result["poly"],"normal orbit",result["cycle"])
    print("classes",len(result["rows"]),result["orbits"],"rank blocks",result["catalog"],"profiles",result["profiles"])
    print("totals",result["total"])
    if args.tamper:
        controls(result)
    print("VERIFIED five-cycle Frobenius block counts")
