#!/usr/bin/env python3
"""Two characteristic-three block catalogues of twisted Hermitian type.

In both catalogues rows of the grid are individually stable. The scalar
applied to the horizontal position is +1 (Hermitian) or -1 (reflected).
"""
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
import argparse
import json
import sys
from local3 import (ADD,MUL,W,NEG,I,E,power,total,check,field_checks,translations,
                    representatives,combine as combine_rational,last_lookup)
from negation_lift import J,CODE,CUBE,TWIN
from pole3 import verify
from reflection_diag import mixed_data

ROOT=Path(__file__).resolve().parent
D=(1,-1,2,-2)


def transform(mat,d,k):
    return total(MUL[mat[5*s+(s+d)%5]][W[k*(s+3*d)%5]] for s in I)


def matrices(sign):
    yield bytes(25)
    for j in I:
        for t in product(J,repeat=4-j):
            z=bytes(j)+bytes([1])+bytes(t)
            for a in (1,2):
                y=bytes(MUL[a][CUBE[z[sign*s%5]]] for s in I)
                yield bytes(MUL[u][v] for u in z for v in y)


def catalog(sign):
    rows=defaultdict(lambda:defaultdict(list))
    seen=set()
    for m in matrices(sign):
        check(m not in seen,"duplicate block")
        seen.add(m)
        check(all(CUBE[m[5*s+t]]==m[5*(sign*t%5)+sign*s%5] for s in I for t in I),"transpose relation")
        p=m[::6]
        q=[transform(m,d,0) for d in D]
        if sign==1:
            check(all(v in (0,1,2) for v in p),"Hermitian diagonal")
            check(CUBE[q[0]]==q[1] and CUBE[q[2]]==q[3],"Hermitian shifts")
            label=CODE[q[0]]+9*CODE[q[2]]
            coeff=tuple(transform(m,d,k) for d in (1,2) for k in (1,2))
        else:
            check(all(p[-s%5]==CUBE[p[s]] for s in I),"reflected diagonal")
            check(all(v in (0,1,2) for v in q),"rational shifts")
            label=sum(v*3**i for i,v in enumerate(q))
            coeff=tuple(transform(m,d,1) for d in D)
        rows[p][label].append(coeff)
    check(len(rows)==243 and len(seen)==14763,"Hermitian catalog")
    return {p:{i:tuple(r) for i,r in tab.items()} for p,tab in rows.items()}


def pure_hermitian():
    seq=[]
    for a in J:
        if MUL[a][CUBE[a]]!=2:
            continue
        for b in range(1,81):
            c=TWIN[b]
            w=(a,b,c,power(c,9),power(b,9))
            check(all(MUL[CUBE[w[t]]][w[2*t%5]]==2 for t in I),"vertical norm")
            r=bytes(MUL[2][total(MUL[q][W[-t*i%5]] for t,q in enumerate(w))] for i in I)
            check(all(total(MUL[q][W[t*i%5]] for i,q in enumerate(r))==w[t] for t in I),"inverse")
            seq.append(tuple(CODE[x] for x in r))
    check(len(set(seq))==len(seq)==320,"vertical choices")
    opts=[tuple(x+9*y for x,y in zip(a,b)) for a,b in product(seq,repeat=2)]
    masks=[[0]*81 for _ in I]
    for k,seq in enumerate(opts):
        for i,t in enumerate(seq):
            masks[i][t]|=1<<k
    return opts,masks


@lru_cache(None)
def lookup(last):
    out=[]
    for a in E:
        table=defaultdict(list)
        for row in last:
            u=ADD[a][row[0]]
            if u:
                b=ADD[TWIN[u]][NEG[row[1]]]
                table[b].append(row)
        out.append(dict(table))
    return out


def satisfies(rows,order):
    for t in (1,2,3,4):
        for k in (0,2):
            f=total(MUL[row[k]][W[t*i%5]] for row,i in zip(rows,order))
            g=total(MUL[row[k+1]][W[2*t*i%5]] for row,i in zip(rows,order))
            if TWIN[f]!=g:
                return False
    return True


def lift(lists,n):
    order=sorted(I,key=lambda j:len(lists[j]))
    a,b,c,d,e=(lists[j] for j in order)
    count=len(a)*len(b)*len(c)*len(d)
    n[1]+=count*len(e)
    n[2]+=count
    tab=lookup(e)
    add=ADD
    for f,g,h,j in product(a,b,c,d):
        u=add[add[f[0]][g[0]]][add[h[0]][j[0]]]
        v=add[add[f[1]][g[1]]][add[h[1]][j[1]]]
        last=tab[u].get(v)
        if last is None:
            continue
        n[3]+=len(last)
        w=add[add[f[2]][g[2]]][add[h[2]][j[2]]]
        z=add[add[f[3]][g[3]]][add[h[3]][j[3]]]
        for l in last:
            if TWIN[add[w][l[2]]]!=add[z][l[3]]:
                continue
            n[4]+=1
            if satisfies((f,g,h,j,l),order):
                n[5]+=1


def combine(p,opts,masks,rows):
    d=[rows[p[5*i:5*i+5]] for i in I]
    q=(1<<len(opts))-1
    for i,tab in enumerate(d):
        q&=sum(masks[i][c] for c in tab)
    n=[q.bit_count(),0,0,0,0,0]
    for index,z in enumerate(q.to_bytes((len(opts)+7)//8,"little")):
        while z:
            k=z&-z
            z-=k
            r=opts[8*index+k.bit_length()-1]
            lift([t[c] for t,c in zip(d,r)],n)
    return n


def compute(sign,verbose=False):
    field_checks()
    rows=catalog(sign)
    if sign==1:
        data=representatives()
        opts,masks=pure_hermitian()
        fn=combine
    else:
        data=mixed_data()
        opts,masks=translations()
        fn=combine_rational
    counts=[]
    for j,(p,m) in enumerate(data):
        n=fn(p,opts,masks,rows)
        if verbose and (j%100==0 or n[-1]):
            print("orbit",j,n,flush=True,file=sys.stderr)
        counts.append([list(p),m,n])
    totals=[sum(r[2][i] for r in counts) for i in range(6)]
    lookup.cache_clear()
    last_lookup.cache_clear()
    return dict(sign=sign,profiles=len(opts),orbits=sorted([x,y] for x,y in Counter(m for p,m in data).items()),
                blocks=sum(len(r) for b in rows.values() for r in b.values()),total=totals,rows=counts)


def controls(c):
    raw=json.dumps(c)
    for key in ("duplicate","float","bool","nan","sign","profiles","orbit","weight","diag","sum","final","omit"):
        q=json.loads(raw)
        if key=="duplicate":
            bad='{"rows":[],'+raw[1:]
        elif key in ("float","bool","nan"):
            bad=raw.replace('"blocks": 14763','"blocks": '+{"float":"14763.0","bool":"true","nan":"NaN"}[key],1)
        else:
            if key=="sign":q["sign"]*=-1
            if key=="profiles":q["profiles"]+=1
            if key=="orbit":q["orbits"].pop()
            if key=="weight":q["rows"][1][1]-=1
            if key=="diag":q["rows"][0][0][0]^=1
            if key=="sum":q["total"][2]-=1
            if key=="final":q["rows"][1][2][-1]+=1
            if key=="omit":q["rows"].pop()
            bad=json.dumps(q)
        check(raw!=bad,"tamper setup")
        try:
            verify(bad,c)
        except ValueError as err:
            print("REJECT",key,err)
        else:
            raise RuntimeError(key)
    from local3 import lift as rational_lift
    op=lift if c["sign"]==1 else rational_lift
    for i in I:
        t=[((0,0,0,0),) for _ in I]
        # A spike at a nonzero row in the Hermitian case has phase w^{ti};
        # its partner has phase w^{2ti}, and 3ti+2ti=0.
        t[i]=((1,2,1,2),)
        n=[0]*6
        op(t,n)
        check(n==[0,1,1,1,1,1],"positive spike")
        t[i]=((1,2,1,1),)
        n=[0]*6
        op(t,n)
        check(n==[0,1,1,1,0,0],"negative spike")
    print("CONTROL five matching spikes and five incompatible spikes")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    cli.add_argument("--verbose",action="store_true")
    cli.add_argument("--reflected",action="store_true")
    args=cli.parse_args()
    name="transpose_mixed" if args.reflected else "transpose_fixed"
    dest=ROOT/(name+".json")
    result=compute(-1 if args.reflected else 1,args.verbose)
    if args.generate:
        dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
    verify(dest.read_text(),result)
    print("type",name,"orbits",result["orbits"])
    print("blocks",result["blocks"],"profiles",result["profiles"])
    print("totals",result["total"])
    if args.tamper:
        controls(result)
    print("VERIFIED transpose-twisted block counts in characteristic three")
