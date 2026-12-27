#!/usr/bin/env python3
"""Exact row lifts for Frobenius acting by the shear (i,s)->(i,s+i).

Frequencies one and minus one in a moving row have factors L_i,L_-i
in F(3^20). The product L_i*L_-j is a known F81 multiple of L_(i-j).
The zero coefficient therefore tests two sums of rowwise products.
"""
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
import argparse
import json
import sys
from local3 import (ADD,MUL,NEG,I,E,ROOTS,total,check,field_checks,power,
                    translations,rank_one_catalog)
from pole3 import verify
from negation_lift import CODE
from transpose_lift import pure_hermitian,catalog as herm_center
from cycle3 import Field,ordinary,hermitian,amp,D
from cycle_finalists import add,times,emit,ZERO,ONE,power20
from shear_diag import reps,NINTH,check_direct

ROOT=Path(__file__).resolve().parent
INV=[0]+[power(x,79) for x in range(1,81)]
NEEDED=bytes(ADD[2][NEG[v]] for v in E)


def scalar(q,x):
    return bytes(MUL[q][v] for v in x)


def delta_factors(B):
    l=[]
    for i in I:
        u=ZERO
        for j in I:
            u=add(u,bytes(ROOTS[(i*j)%5][v] for v in emit((B.e[j],0))))
        check(power20(u,81)==bytes(ROOTS[i][v] for v in u),"eigenbasis")
        l.append(u)
    check(l[0]==ONE and all(times(l[i],l[-i%5])==ONE for i in I),"dual factors")
    c=[]
    for i in I:
        row=[]
        for j in I:
            x=times(l[i],l[-j%5])
            y=l[(i-j)%5]
            a=next(t for t in I if y[t])
            u=MUL[x[a]][INV[y[a]]]
            check(u and scalar(u,y)==x,"structure constant")
            row.append(u)
        c.append(row)
    return c


def saved(u,v,w,z):
    # v,z are already at horizontal frequency -1 on the negative steps.
    return MUL[u][v],MUL[w][z],u,v,w,z


def catalog(B,trans):
    data=[defaultdict(lambda:defaultdict(list)) for _ in I]
    mid=herm_center(1) if trans else rank_one_catalog()
    for p,tab in mid.items():
        for code,seq in tab.items():
            for u,v,w,z in seq:
                if trans:
                    v,z=power(v,27),power(z,27)
                else:
                    v,z=NINTH[v],NINTH[z]
                data[0][p][code].append(saved(u,v,w,z))
    def rot(x,j):
        return bytes(x[(j*s)%5] for s in I)
    for p,q in (hermitian(B) if trans else ordinary(B)):
        for i in (1,2,3,4):
            j=pow(i,-1,5)
            a=[rot(q[D.index(((d*j+2)%5)-2)],j) for d in D]
            if trans:
                code=CODE[total(a[0])]+9*CODE[total(a[2])]
            else:
                code=sum(total(v)*3**k for k,v in enumerate(a))
            u,v,w,z=[amp(y,d,1 if d>0 else -1) for d,y in zip(D,a)]
            data[i][rot(p,j)][code].append(saved(u,v,w,z))
    tables=[{p:{c:tuple(seq) for c,seq in a.items()} for p,a in row.items()} for row in data]
    for tab in tables:
        check(len(tab)==243 and sum(len(s) for a in tab.values() for s in a.values())
              ==(14763 if trans else 29283),"row catalogue")
    return tables


def full_test(rows,c):
    for l in (1,2,3,4):
        for d in (2,4):
            y=total(MUL[c[i][(i-l)%5]][MUL[rows[i][d]][rows[(i-l)%5][d+1]]] for i in I)
            if y:
                return False
    return True


@lru_cache(maxsize=None)
def lookup(group):
    tab=defaultdict(list)
    partial=Counter()
    for r in group:
        partial[NEEDED[r[0]]]+=1
        tab[NEEDED[r[0]]*81+NEEDED[r[1]]].append(r)
    return bytes(partial[i] for i in E),dict(tab)


def lift(seq,n,coef):
    order=sorted(I,key=lambda j:len(seq[j]))
    a,b,c,d,e=(seq[j] for j in order)
    k=len(a)*len(b)*len(c)*len(d)
    n[1]+=k*len(e)
    n[2]+=k
    sizes,table=lookup(e)
    add0=ADD
    for f,g,h,j in product(a,b,c,d):
        u=add0[add0[f[0]][g[0]]][add0[h[0]][j[0]]]
        if not sizes[u]:
            continue
        n[3]+=sizes[u]
        v=add0[add0[f[1]][g[1]]][add0[h[1]][j[1]]]
        last=table.get(81*u+v)
        if not last:
            continue
        n[4]+=len(last)
        for t in last:
            r=[None]*5
            for i,x in zip(order,(f,g,h,j,t)):
                r[i]=x
            if full_test(r,coef):
                n[5]+=1


def combine(p,opts,masks,table,coef):
    rows=[table[i][p[5*i:5*i+5]] for i in I]
    q=(1<<len(opts))-1
    for i,g in enumerate(rows):
        q&=sum(masks[i][c] for c in g)
    n=[q.bit_count(),0,0,0,0,0]
    for k,w in enumerate(q.to_bytes((len(opts)+7)//8,"little")):
        while w:
            b=w&-w
            w-=b
            t=opts[k*8+b.bit_length()-1]
            lift([r[c] for r,c in zip(rows,t)],n,coef)
    return n


def controls(coef):
    z=(saved(0,0,0,0),)
    m=(saved(1,2,1,2),)
    for i in I:
        a=[z]*5
        a[i]=m
        q=[0]*6
        lift(a,q,coef)
        check(q==[0,1,1,1,1,1],"one-row compatible")
        a[(i+1)%5]=(saved(1,0,0,0),)
        q=[0]*6
        lift(a,q,coef)
        check(q==[0,1,1,1,1,0],"cross term required")
        a[i]=(saved(1,2,1,1),)
        q=[0]*6
        lift(a,q,coef)
        check(q==[0,1,1,1,0,0],"second shift required")


def compute(trans,verbose=False):
    field_checks()
    B=Field()
    coef=delta_factors(B)
    controls(coef)
    tables=catalog(B,trans)
    opts,masks=pure_hermitian() if trans else translations()
    data=reps(B,1,verbose)
    records=[]
    for j,(p,mass) in enumerate(data):
        n=combine(p,opts,masks,tables,coef)
        if verbose and (j%100==0 or n[-1]):
            print("row",j,n,file=sys.stderr,flush=True)
        records.append([list(p),mass,n])
    lookup.cache_clear()
    return dict(type="transpose" if trans else "ordinary",coefficients=coef,
                orbits=sorted([s,m] for s,m in Counter(n for p,n in data).items()),
                profiles=len(opts),total=[sum(a[2][i] for a in records) for i in range(6)],rows=records)


def tamper(c):
    raw=json.dumps(c)
    for k in ("duplicate","decimal","nan","boolean","mode","coefficient","profiles","orbit",
              "diag","mass","prefix","sum","last","omit"):
        q=json.loads(raw)
        if k=="duplicate":
            bad='{"rows":[],'+raw[1:]
        elif k in ("decimal","nan","boolean"):
            z=str(c["profiles"])
            bad=raw.replace('"profiles": '+z,'"profiles": '+{"decimal":z+".0","nan":"NaN","boolean":"true"}[k],1)
        else:
            if k=="mode":q["type"]="wrong"
            if k=="coefficient":q["coefficients"][2][3]^=1
            if k=="profiles":q["profiles"]+=1
            if k=="orbit":q["orbits"].pop()
            if k=="diag":q["rows"][0][0][3]^=1
            if k=="mass":q["rows"][1][1]+=1
            if k=="prefix":q["rows"][2][2][2]-=1
            if k=="sum":q["total"][4]-=1
            if k=="last":q["total"][-1]+=1
            if k=="omit":q["rows"].pop()
            bad=json.dumps(q)
        check(bad!=raw,"tamper setup")
        try:
            verify(bad,c)
        except ValueError as err:
            print("REJECT",k,err)
        else:
            raise RuntimeError(k)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    cli.add_argument("--verbose",action="store_true")
    cli.add_argument("--transpose",action="store_true")
    args=cli.parse_args()
    dest=ROOT/("shear_transpose.json" if args.transpose else "shear_lift.json")
    result=compute(args.transpose,args.verbose)
    if args.generate:
        dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
    verify(dest.read_text(),result)
    print("mode",result["type"],"basis factors",result["coefficients"])
    print("orbits",len(result["rows"]),result["orbits"],"profiles",result["profiles"])
    print("totals",result["total"])
    if args.tamper:
        tamper(result)
    print("VERIFIED positive shear rank-one blocks")
