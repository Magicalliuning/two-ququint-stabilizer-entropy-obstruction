#!/usr/bin/env python3
"""The two Frobenius forms with a reflection and a 5-cycle.

All field calculations are exact. A table labelled by a multiplicative
exponent describes one NONCENTRAL block; exponent -1 denotes zero.
One uses no rank constraint on the deconvolved matrices. Enumerate rank
one in the original coordinates before applying the change of basis.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import argparse
import json
import sys
from local3 import ADD,MUL,W,NEG,I,E,power,total,check,field_checks,TWIN as PLAIN
from negation_lift import (CUBE,CODE,J,ROOTS,TWIN as TRANS,move,
                           profiles as trans_profiles)
from reflection_diag import move_map,rebuild,test,L,star
from reflection_lift import profiles as plain_profiles
from cycle3 import Field,catalog,amp,D
from pole3 import verify

ROOT=Path(__file__).resolve().parent
ORDER=9**5-1
COUNT=ORDER//8
R=range(COUNT)
K=range(81)


def diagonals():
    freq=set()
    for a,b in L:
        for _ in range(4):
            freq.add((a,b))
            a,b=star(a,b)
    check(len(freq)==24 and (0,0) not in freq,"frequency coverage")
    gens=[move_map(1,2,0),move_map(1,1,1)]
    seen=set()
    data=[]
    for k in product(range(10),repeat=6):
        b=bytes(k)
        if b in seen:
            continue
        acc=[b]
        seen.add(b)
        for t in acc:
            for op in gens:
                q=move(t,op)
                if q not in seen:
                    seen.add(q)
                    acc.append(q)
        p=rebuild(b)
        test(p)
        data.append((bytes(p[5*s+i] for i in I for s in I),len(acc)))
    check(len(data)==len(set(x for x,_ in data)),"diagonal representatives")
    check(len(seen)==sum(n for p,n in data)==10**6,"orbit mass")
    return sorted(data)


def field_power(B,x,n):
    a=(1,0)
    while n:
        if n%2:
            a=B.product9(a,x)
        n//=2
        x=B.product9(x,x)
    return a


def primitive(B):
    for a in range(1,243):
        for b in range(1,243):
            g=(a,b)
            # Require a full cycle, verified by the orbit below.
            if all(field_power(B,g,ORDER//q)!=(1,0) for q in (2,11,61)):
                return g
    raise ValueError("primitive element")


class Tables:
    def __init__(self,B,trans):
        self.B=B
        g=primitive(B)
        self.g=g
        v=(1,0)
        exps=[]
        for _ in range(ORDER):
            exps.append(v)
            v=B.product9(v,g)
        check(v==(1,0) and len(set(exps))==ORDER,"full primitive orbit")
        check(set(exps[::COUNT])==set(product(range(3),repeat=2))-{(0,0)},"scalars")
        self.exps=exps
        self.index={B.norm9(z):e for e,z in enumerate(exps)}
        check(len(self.index)==ORDER and bytes(5) not in self.index,"coefficient bijection")
        self.index[bytes(5)]=-1
        self.trans=trans
        self.twin=TRANS if trans else PLAIN
        # At a nonzero diagonal p=g^e take x=p*g^j, y=g^(-j).
        # Then x*tau^d(y) has exponent e + (1-729^d)*j.
        self.angles=[(1-pow(729,d%5,ORDER))%ORDER for d in D]
        for d in D:
            check(B.tau(g,d)==exps[pow(729,d%5,ORDER)],"tau exponent")
        self.deltas=tuple(tuple((k*j)%ORDER for k in self.angles) for j in R)
        check(len(set(r[0] for r in self.deltas))==COUNT,"independent lines")
        def data(z):
            q=B.norm9(z)
            c=bytes(CUBE[t] for t in q)
            if trans:
                return CODE[total(q)],amp(q,1,1),amp(q,1,2),amp(c,-1,1),amp(c,-1,2)
            return CODE[total(q)],amp(q,1,1),amp(q,-1,1),amp(c,1,1),amp(c,-1,1)
        values=[data(z) for z in exps]
        self.q,self.f,self.g2,self.h,self.j2=(bytes(row)*2 for row in zip(*values))
        # Use the same phase convention at both slopes t and 3t (or t).
        self.factors=[]
        for t in (1,2,3,4):
            s=(3*t if trans else t)%5
            self.factors.append((ROOTS[t],ROOTS[-t%5],ROOTS[2*t%5],ROOTS[-2*t%5],
                                 ROOTS[s],ROOTS[-s%5],ROOTS[2*s%5],ROOTS[-2*s%5]))

    def build(self,e):
        groups=[None]*6561
        if e<0:
            groups[0]=[(0,0,0,0,0,0,-1,-1)]
            return groups
        add=ADD
        q,f,g,h,j=self.q,self.f,self.g2,self.h,self.j2
        # Keep the transverse pair's four contributions and the two
        # exponents used only for the final d=2 test.
        if self.trans:
            for a,b,c,d in self.deltas:
                a+=e
                b+=e
                c+=e
                d+=e
                code=q[a]+9*q[b]+81*q[c]+729*q[d]
                m=groups[code]
                if m is None:
                    m=groups[code]=[]
                u,v,w,z=f[a],g[a],h[b],j[b]
                m.append((add[u][w],add[v][z],u,v,w,z,c,d))
        else:
            for a,b,c,d in self.deltas:
                a+=e
                b+=e
                c+=e
                d+=e
                code=q[a]+9*q[b]+81*q[c]+729*q[d]
                m=groups[code]
                if m is None:
                    m=groups[code]=[]
                u,v,w,z=f[a],g[b],h[a],j[b]
                m.append((add[u][w],add[v][z],u,v,w,z,c,d))
        return groups

    def second(self,row):
        a,b=row[6:8]
        if a<0:
            return (0,0,0,0)
        # Shift 1 to shift 2 by changing the half-translation phase.
        f,g,h,j=self.f,self.g2,self.h,self.j2
        if self.trans:
            return ROOTS[3][f[a]],ROOTS[1][g[a]],ROOTS[2][h[b]],ROOTS[4][j[b]]
        return ROOTS[3][f[a]],ROOTS[2][g[b]],ROOTS[3][h[a]],ROOTS[2][j[b]]

    def last(self,r,a,b):
        u,v,w,z=self.second(a)
        m,n,p,q=self.second(b)
        for t in I:
            s=(3*t if self.trans else t)%5
            f=total((r[2],ROOTS[t][u],ROOTS[-t%5][w],ROOTS[2*t%5][m],ROOTS[-2*t%5][p]))
            g=total((r[3],ROOTS[s][v],ROOTS[-s%5][z],ROOTS[2*s%5][n],ROOTS[-2*s%5][q]))
            if self.twin[f]!=g:
                return False
        return True

    def direct(self,e,t):
        """Literal block reconstruction from two vectors, no exponent shortcuts."""
        B=self.B
        if e<0:
            return 0,(0,)*6,(0,)*4
        p=self.exps[e]
        x=B.product9(p,self.exps[t])
        y=self.exps[-t%ORDER]
        check(B.product9(x,y)==p,"factor product")
        q={d:B.norm9(B.product9(x,B.tau(y,d))) for d in D}
        r={d:bytes(CUBE[q[-d][(s+d)%5]] for s in I) if self.trans
              else bytes(CUBE[u] for u in q[d]) for d in D}
        code=sum(9**i*CODE[total(q[d])] for i,d in enumerate(D))
        def parts(d):
            return (amp(q[d],d,1),amp(q[d],d,2) if self.trans else amp(q[-d],-d,1),
                    amp(r[d],d,1),amp(r[d],d,2) if self.trans else amp(r[-d],-d,1))
        u,v,w,z=parts(1)
        return code,(ADD[u][w],ADD[v][z],u,v,w,z),parts(2)

    def controls(self):
        n=0
        for e in (-1,0,13,12345,ORDER-1):
            a=self.build(e)
            check(sum(len(r) for r in a if r)==(1 if e<0 else COUNT),"outside table")
            for t in ((0,) if e<0 else range(0,COUNT,37)):
                code,head,tail=self.direct(e,t)
                rest=(-1,-1) if e<0 else tuple(e+v for v in self.deltas[t][2:])
                r=head+rest
                check(r in a[code] and self.second(r)==tail,"direct block test")
                n+=1
        for i in range(1,81):
            check((MUL[CUBE[i]][self.twin[i]] if self.trans else
                   MUL[i][power(self.twin[i],9)])==2,"paired reciprocal")
        return n


def center(entries,opts,twin):
    result=[]
    for code,rows in sorted(entries.items()):
        tab=[[None]*81 for _ in K]
        for r in rows:
            x,y=r[:2]
            for i in K:
                f=ADD[i][x]
                if f:
                    j=ADD[twin[f]][NEG[y]]
                    if tab[i][j] is None:
                        tab[i][j]=[]
                    tab[i][j].append(r)
        result.append((opts[code],len(rows),tab))
    return result


def join(T,central,one,two):
    n0=n1=n2=n3=n4=n5=n6=n7=0
    found=[]
    add=ADD
    twin=T.twin
    factors=T.factors
    for pairs,total0,lookup in central:
        for u,v in pairs:
            left=one[u]
            if left is None:
                continue
            right=two[v]
            if right is None:
                continue
            n0+=1
            n1+=len(left)*len(right)*total0
            for g in left:
                a=add[g[0]]
                b=add[g[1]]
                for h in right:
                    last=lookup[a[h[0]]][b[h[1]]]
                    if last is None:
                        continue
                    for f in last:
                        n2+=1
                        for t,(A,B,C,D0,L0,M,N,O) in enumerate(factors):
                            x=add[f[0]][add[add[A[g[2]]][B[g[4]]]][add[C[h[2]]][D0[h[4]]]]]
                            y=add[f[1]][add[add[L0[g[3]]][M[g[5]]]][add[N[h[3]]][O[h[5]]]]]
                            if twin[x]!=y:
                                break
                            if t==0:
                                n3+=1
                            elif t==1:
                                n4+=1
                            elif t==2:
                                n5+=1
                            else:
                                n6+=1
                                if T.last(f,g,h):
                                    n7+=1
                                    found.append([list(r) for r in (f,g,h)])
    return [n0,n1,n2,n3,n4,n5,n6,n7],found


def spikes(T):
    opts=[[(0,0)]]
    outside=T.build(-1)
    for f,last in (((1,2,1,2),1),((1,2,1,1),0),((1,1,1,2),-1)):
        n,r=join(T,center({0:[f]},opts,T.twin),outside,outside)
        check(n==[1,1]+([0]*6 if last<0 else [1]*5+[last]),"spike count")
        check(len(r)==max(0,last),"spike pass")


def compute(trans,verbose=False):
    field_checks()
    B=Field()
    T=Tables(B,trans)
    controls=T.controls()
    spikes(T)
    entries=catalog(B,trans)
    opts=trans_profiles() if trans else plain_profiles()
    if verbose:
        print("field",T.g,"controls",controls,"profiles",sum(map(len,opts)),file=sys.stderr,flush=True)
    data=diagonals()
    if verbose:
        print("orbits",len(data),file=sys.stderr,flush=True)
    records=[]
    prev=prev1=None
    for i,(p,mass) in enumerate(data):
        if prev!=p[:5]:
            prev=p[:5]
            central=center(entries[prev],opts,T.twin)
        if prev1!=p[5:10]:
            prev1=p[5:10]
            one=T.build(T.index[prev1])
        two=T.build(T.index[p[10:15]])
        n,found=join(T,central,one,two)
        if verbose and (i%250==0 or found):
            print("row",i,n,file=sys.stderr,flush=True)
        records.append([list(p),mass,n,found])
    totals=[sum(r[2][j] for r in records) for j in range(8)]
    return dict(type="transpose" if trans else "ordinary",poly=list(B.p),normal=list(B.e),
                primitive=list(T.g),angles=T.angles,tests=controls,profiles=sum(map(len,opts)),
                central=sum(len(r) for m in entries.values() for r in m.values()),outside=COUNT,
                orbits=sorted([s,m] for s,m in Counter(m for p,m in data).items()),
                total=totals,rows=records)


def tamper(result):
    raw=json.dumps(result,separators=(",",":"))
    for key in ("duplicate","decimal","nan","boolean","generator","tau","profiles","tests",
                "orbits","catalog","type","basis","diagonal","weight","count","last","omit"):
        if key=="duplicate":
            bad='{"rows":[],'+raw[1:]
        elif key in ("decimal","nan","boolean"):
            bad=raw.replace('"outside":7381','"outside":'+
                            {"decimal":"7381.0","nan":"NaN","boolean":"true"}[key],1)
        else:
            q=json.loads(raw)
            if key=="generator":q["primitive"][0]^=1
            if key=="tau":q["angles"][1]+=1
            if key=="profiles":q["profiles"]-=1
            if key=="tests":q["tests"]-=1
            if key=="orbits":q["orbits"].pop()
            if key=="catalog":q["central"]-=1
            if key=="type":q["type"]="wrong"
            if key=="basis":q["normal"][3]+=1
            if key=="diagonal":q["rows"][5][0][12]^=1
            if key=="weight":q["rows"][0][1]+=1
            if key=="count":q["rows"][-1][2][5]^=1
            if key=="last":q["total"][-1]+=1
            if key=="omit":q["rows"].pop()
            bad=json.dumps(q,separators=(",",":"))
        check(bad!=raw,"tamper setup")
        try:
            verify(bad,result)
        except ValueError as err:
            print("REJECT",key,err)
        else:
            raise RuntimeError(key)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    cli.add_argument("--verbose",action="store_true")
    cli.add_argument("--transpose",action="store_true")
    args=cli.parse_args()
    dest=ROOT/("cycle_reflection_transpose.json" if args.transpose else "cycle_reflection.json")
    result=compute(args.transpose,args.verbose)
    if args.generate:
        dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
    verify(dest.read_text(),result)
    print("mode",result["type"],"generator",result["primitive"],"angles",result["angles"])
    print("orbits",len(result["rows"]),result["orbits"])
    print("central",result["central"],"outside",result["outside"],"profiles",result["profiles"])
    print("direct controls",result["tests"],"spikes",3)
    print("totals",result["total"])
    if args.tamper:
        tamper(result)
    print("VERIFIED reflection plus cycle, rank-one block counts")
