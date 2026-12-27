#!/usr/bin/env python3
"""Rank-one blocks for the reflection-twisted residual problem at three.

Use positions (i,s) with Frobenius acting by (-i,s). The central block
is rational over F3. The two free pairs of rows have entries over F9.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import argparse
import json
import sys
from local3 import (ADD,MUL,W,NEG,E,I,power,total,check,field_checks,rank_one_catalog,TWIN)
from pole3 import verify
from negation_lift import (CUBE,J,N,K,CODE,POWER,G,ROOTS,fft_tables,outside_factors)
from reflection_diag import mixed_data

ROOT=Path(__file__).resolve().parent
NINTH=bytes(power(a,9) for a in E)


def pure_pairs():
    out=[]
    for a in (1,2):
        for b in range(1,81):
            w=bytes((a,b,CUBE[b],power(b,27),NINTH[b]))
            v=bytes(MUL[2][power(w[-t%5],79)] for t in I)
            def invert(seq):
                q=bytes(MUL[2][total(MUL[z][W[-t*i%5]] for t,z in enumerate(seq))] for i in I)
                check(all(total(MUL[z][W[t*i%5]] for i,z in enumerate(q))==seq[t] for t in I),"inversion")
                check(all(q[-i%5]==CUBE[q[i]] for i in I),"row conjugacy")
                return tuple(CODE[x] for x in q)
            u,z=invert(w),invert(v)
            out.append((u[0]+3*z[0],u[1]+9*z[1],u[2]+9*z[2]))
    check(len(set(out))==160,"pure shift pair count")
    return out


def profiles():
    q=pure_pairs()
    table=[[] for _ in K]
    for a,b in product(q,repeat=2):
        table[a[0]+9*b[0]].append((a[1]+81*b[1],a[2]+81*b[2]))
    check(sum(len(set(x)) for x in table)==25600,"two pure shift pairs")
    return table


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
        h,j=NINTH[V[u][0]],NINTH[V[v][0]]
        tab[code].append((add[f][h],add[g][j],f,g,h,j,r))
    return tab


def first_table(z):
    tab=[[None]*81 for _ in K]
    for r in z:
        x,y=r[:2]
        for i in K:
            f=ADD[i][x]
            if f:
                j=ADD[TWIN[f]][NEG[y]]
                if tab[i][j] is None:
                    tab[i][j]=[]
                tab[i][j].append(r)
    return tab


def center_data(entries,opts):
    return [(opts[i],len(rows),first_table(rows)) for i,rows in sorted(entries.items()) if rows]


def direct_h(r,d,k):
    return total(MUL[J[G[r[s]//9][r[(s+d)%5]%9]]][W[k*(s+3*d)%5]] for s in I)


def direct_pair(r,d):
    conj=tuple(9*POWER[t//9]+POWER[t%9] for t in r)
    return (direct_h(r,d,1),direct_h(r,-d,1),direct_h(conj,d,1),direct_h(conj,-d,1))


def terminal(f,g,h):
    # The first shift pair passed at all vertical frequencies. The
    # central catalog stores all four horizontal shifts in the same order.
    def join2(i,a,b,t):
        return total((f[2+i],ROOTS[t][a[i]],ROOTS[-t%5][a[i+2]],
                      ROOTS[2*t%5][b[i]],ROOTS[-2*t%5][b[i+2]]))
    a=direct_pair(g[-1],2)
    b=direct_pair(h[-1],2)
    return all(TWIN[join2(0,a,b,t)]==join2(1,a,b,t) for t in I)


tests=[(ROOTS[t],ROOTS[-t%5],ROOTS[2*t%5],ROOTS[-2*t%5]) for t in (1,2,3,4)]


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


def process(data,opts,verbose=False):
    center_catalog=rank_one_catalog()
    prev=None
    out=[]
    for i,(p,mass) in enumerate(data):
        if prev!=p[:5]:
            prev=p[:5]
            center=center_data(center_catalog[prev],opts)
        a=catalog(p[5:10])
        b=catalog(p[10:15])
        counts,found=join(center,a,b)
        if verbose and (i%50==0 or found):
            print("row",i,"counts",counts,flush=True,file=sys.stderr)
        out.append([list(p),mass,counts,found])
    return out


def rearrange(data):
    # mixed_diag enumerates old coordinates (s,i). Transpose the grid.
    return sorted((bytes(p[5*s+i] for i in I for s in I),m) for p,m in data)


def controls():
    check(all(MUL[x][NINTH[TWIN[x]]]==2 for x in range(1,81)),"paired reciprocal")
    ctab=first_table([(1,2,0,0),(2,2,0,0),(3,7,0,0)])
    for a,b in product(K,repeat=2):
        q=[r for r in ((1,2,0,0),(2,2,0,0),(3,7,0,0)) if
           MUL[ADD[a][r[0]]][NINTH[ADD[b][r[1]]]]==2]
        check((ctab[a][b] or [])==q,"completion lookup")
    check((1,2,0,0) in ctab[0][0],"positive completion")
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
    tests_count=controls()
    opts=profiles()
    data=rearrange(mixed_data())
    result=process(data,opts,verbose)
    totals=[sum(row[2][i] for row in result) for i in range(8)]
    return dict(controls=tests_count,orbits=sorted([s,m] for s,m in Counter(m for p,m in data).items()),
                profiles=sum(map(len,opts)),table=[len(t) for t in opts],total=totals,rows=result)


def tamper(result):
    raw=json.dumps(result)
    for mode in ("duplicate","float","boolean","nan","control","orbit","shift","class",
                 "diagonal","weight","raw","filter","final","omit"):
        q=json.loads(raw)
        if mode=="duplicate":
            bad='{"rows":[],'+raw[1:]
        elif mode in ("float","boolean","nan"):
            bad=raw.replace('"profiles": 25600','"profiles": '+{"float":"25600.0","boolean":"true","nan":"NaN"}[mode],1)
        else:
            if mode=="control":q["controls"]-=1
            if mode=="orbit":q["orbits"].pop()
            if mode=="shift":q["table"][0]+=1
            if mode=="class":q["rows"][1]=q["rows"][0]
            if mode=="diagonal":q["rows"][2][0][4]^=1
            if mode=="weight":q["rows"][-1][1]+=1
            if mode=="raw":q["total"][1]-=1
            if mode=="filter":q["rows"][0][2][4]^=1
            if mode=="final":q["total"][-1]+=1
            if mode=="omit":q["rows"].pop()
            bad=json.dumps(q)
        check(raw!=bad,"tamper test setup")
        try:
            verify(bad,result)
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
    dest=ROOT/"reflection_lift.json"
    result=compute(args.verbose)
    if args.generate:
        dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
    verify(dest.read_text(),result)
    print("controls",result["controls"])
    print("orbits",result["orbits"],"profiles",result["profiles"])
    print("totals",result["total"])
    if args.tamper:
        tamper(result)
    print("VERIFIED reflection twist, selected hyperplane counts in characteristic three")
