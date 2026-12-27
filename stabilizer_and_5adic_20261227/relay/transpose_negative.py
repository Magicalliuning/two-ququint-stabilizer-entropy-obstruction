#!/usr/bin/env python3
"""Integral transpose-negation problem over F9, with conjugate opposite rows."""
from collections import Counter
from pathlib import Path
import argparse
import json
import sys
from local3 import ADD,MUL,I,TWIN,check,total,field_checks
from pole3 import verify
from negation_lift import (J,CODE,CUBE,POWER,G,ROOTS,fft_tables,outside_factors,representatives)
from reflection_lift import (profiles,center_data,direct_h,tests)
from transpose_lift import catalog as fixed_catalog

ROOT=Path(__file__).resolve().parent


def catalog(p):
    links,Q,U,V=fft_tables()
    A,B,C,D,F=links
    tab=[[] for _ in range(6561)]
    add=ADD
    for r in outside_factors(p):
        a,b,c,d,e=r
        u=A[a][b]+B[b][c]+C[c][d]+D[d][e]+F[e][a]
        v=A[b][a]+B[c][b]+C[d][c]+D[e][d]+F[a][e]
        w=A[a][c]+B[b][d]+C[c][e]+D[d][a]+F[e][b]
        z=A[c][a]+B[d][b]+C[e][c]+D[a][d]+F[b][e]
        code=Q[u]+9*Q[v]+81*Q[w]+729*Q[z]
        f,g=U[u][0],U[v][0]
        h,j=V[u][0],V[v][0]
        tab[code].append((add[f][h],add[g][j],f,g,h,j,r))
    return tab


def direct_pair(r,d):
    conj=tuple(9*POWER[r[-s%5]%9]+POWER[r[-s%5]//9] for s in I)
    return (direct_h(r,d,1),direct_h(r,-d,1),direct_h(conj,d,1),direct_h(conj,-d,1))


def terminal(f,g,h):
    def join2(i,a,b,t):
        return total((f[2+i],ROOTS[t][a[i]],ROOTS[-t%5][a[i+2]],
                      ROOTS[2*t%5][b[i]],ROOTS[-2*t%5][b[i+2]]))
    a=direct_pair(g[-1],2)
    b=direct_pair(h[-1],2)
    return all(TWIN[join2(0,a,b,t)]==join2(1,a,b,t) for t in I)


def join(center,one,two):
    n0=n1=n2=n3=n4=n5=n6=n7=0
    found=[]
    add=ADD
    twin=TWIN
    for pairs,total0,lookup in center:
        for u,v in pairs:
            left=one[u]
            if not left:
                continue
            right=two[v]
            if not right:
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
                        for t,(A,B,C,D) in enumerate(tests):
                            x=add[f[0]][add[add[A[g[2]]][B[g[4]]]][add[C[h[2]]][D[h[4]]]]]
                            y=add[f[1]][add[add[A[g[3]]][B[g[5]]]][add[C[h[3]]][D[h[5]]]]]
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
                                if terminal(f,g,h):
                                    n7+=1
                                    found.append([list(r) for r in (f,g[-1],h[-1])])
    return [n0,n1,n2,n3,n4,n5,n6,n7],found


def controls():
    checks=0
    for p in (bytes(5),bytes((1,2,36,37,38)),bytes((0,0,2,0,74))):
        tab=catalog(p)
        zeros=p.count(0)
        expected=1+(17**5-2*9**5+1)//8 if zeros==5 else 8**(4-zeros)*17**zeros
        check(sum(map(len,tab))==expected,"block count")
        for code,group in enumerate(tab):
            if code%37 or not group:
                continue
            for rec in (group[0],group[-1]):
                r=rec[-1]
                check(bytes(J[G[s//9][s%9]] for s in r)==p,"diagonal")
                m=sum(CODE[direct_h(r,d,0)]*9**j for j,d in enumerate((1,-1,2,-2)))
                check(code==m,"direct shift")
                check(rec[2:6]==direct_pair(r,1),"direct components")
                checks+=1
    check(checks>100,"catalog tests")
    return checks


def compute(verbose=False):
    field_checks()
    checks_count=controls()
    data=representatives()
    opts=profiles()
    central=fixed_catalog(-1)
    prev=None
    out=[]
    for i,(p,mass) in enumerate(data):
        if prev!=p[:5]:
            prev=p[:5]
            center=center_data(central[prev],opts)
        a=catalog(p[5:10])
        b=catalog(p[10:15])
        counts,found=join(center,a,b)
        if verbose and (i%50==0 or found):
            print("row",i,"counts",counts,flush=True,file=sys.stderr)
        out.append([list(p),mass,counts,found])
    totals=[sum(row[2][i] for row in out) for i in range(8)]
    return dict(controls=checks_count,orbits=sorted([s,m] for s,m in Counter(m for p,m in data).items()),
                profiles=sum(map(len,opts)),table=[len(t) for t in opts],total=totals,rows=out)


if __name__=="__main__":
    from reflection_lift import tamper
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    cli.add_argument("--verbose",action="store_true")
    args=cli.parse_args()
    dest=ROOT/"transpose_negative.json"
    result=compute(args.verbose)
    if args.generate:
        dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
    verify(dest.read_text(),result)
    print("controls",result["controls"])
    print("orbits",result["orbits"],"profiles",result["profiles"])
    print("totals",result["total"])
    if args.tamper:
        tamper(result)
    print("VERIFIED transpose-negation, selected hyperplane counts in characteristic three")
