#!/usr/bin/env python3
"""Five independent symmetric blocks over F9 subject to a flat hyperplane.

The diagonal coefficients at horizontal frequencies 1 and 2 give two
independent lists of 100000 columns. Join them by five bit sets, one for
each row. No unmerged data or nonstandard packages are used.
"""
from collections import defaultdict,Counter
from itertools import product
from pathlib import Path
import argparse
import json
import sys
from local3 import (I,E,ETA,W,ADD,MUL,NEG,ROOTS,power,total,check,field_checks)
from negation_lift import J,CODE
from pole3 import verify

ROOT=Path(__file__).resolve().parent
NINTH=bytes(power(v,9) for v in E)
ALPH=bytes(v for v in E if power(v,10)==2)
SQUARE={MUL[x][x] for x in J}
A=next(x for x in J if x not in SQUARE)
FULL=10**5


def fft(x,k):
    return total(ROOTS[(i*k)%5][v] for i,v in enumerate(x))


def ifft(h):
    return bytes(MUL[2][fft(h,-i)] for i in I)


def pure_shifts(diagonal):
    out=[]
    for a,b,c in product((1,) if diagonal else (ETA,NEG[ETA]),ALPH,ALPH):
        h=bytes((a,b,c,NINTH[c],NINTH[b]))
        y=ifft(h)
        check(all(t in J for t in y) and all(fft(y,i)==h[i] for i in I),"pure shift")
        out.append(y)
    check(len(out)==len(set(out))==(100 if diagonal else 200),"shift choices")
    return out


def masks(size,streams):
    out=[]
    for seq in streams:
        table=[bytearray((size+7)//8) for _ in E]
        for i,v in enumerate(seq):
            table[v][i//8]|=1<<(i%8)
        vals=[int.from_bytes(b,"little") for b in table]
        check(sum(vals)==(1<<size)-1 and sum(x.bit_count() for x in vals)==size,"bits")
        out.append(vals)
    return out


def indices(z):
    # Bound the scan by returning immediately when the intersection is empty.
    if not z:
        return
    for j,b in enumerate(z.to_bytes((z.bit_length()+7)//8,"little")):
        while b:
            h=b&-b
            b-=h
            yield 8*j+h.bit_length()-1


def make_rows():
    out=defaultdict(lambda:defaultdict(list))
    out[bytes(5)][0].append((0,0,0,0))
    # Every nonzero symmetric rank-one block is a*x*x^T. Only one
    # scalar square class need be selected for each fixed diagonal.
    for a in (1,A):
        for x in product(J,repeat=5):
            b=next((v for v in x if v),0)
            if not b or b>NEG[b]:
                continue
            y=bytes(MUL[a][s] for s in x)
            p=bytes(MUL[u][v] for u,v in zip(x,y))
            def h(d,k):
                return total(ROOTS[(k*(s+3*d))%5][MUL[x[s]][y[(s+d)%5]]] for s in I)
            c=CODE[h(1,0)]+9*CODE[h(2,0)]
            out[p][c].append(tuple(h(d,k) for d in (1,2) for k in (1,2)))
    rows={p:{k:tuple(r) for k,r in b.items()} for p,b in out.items()}
    check(len(rows)==2*5**5-1,"row diagonals")
    check(sum(len(r) for a in rows.values() for r in a.values())==9**5,"symmetric blocks")
    for p,a in rows.items():
        check(sum(map(len,a.values()))==(1<<max(0,4-p.count(0))),"sign choices")
    return rows


def quotient(data,moves):
    todo=set(data)
    reps=[]
    for k in sorted(data):
        if k not in todo:
            continue
        todo.remove(k)
        acc=[k]
        seen={k}
        for t in acc:
            for f in moves:
                x=f(t)
                if x not in seen:
                    check(x in todo,"representative map")
                    todo.remove(x)
                    seen.add(x)
                    acc.append(x)
        reps.append((k,len(seen)))
    check(not todo and sum(n for k,n in reps)==len(data),"orbit weight")
    return reps


def diag_data(rows):
    m=pure_shifts(True)
    mrep=quotient(m,[lambda z:bytes(z[2*i%5] for i in I),lambda z:z[1:]+z[:1]])
    column=[ifft(h) for h in product(ALPH,repeat=5)]
    check(len(column)==len(set(column))==FULL,"Fourier columns")
    # At horizontal frequency one, s -> s+c*i+d multiplies by
    # w^(-c*i-d); s -> -s raises each component to power 9.
    urep=quotient(column,[lambda z:bytes(ROOTS[1][v] for v in z),
                          lambda z:bytes(ROOTS[i][v] for i,v in enumerate(z)),
                          lambda z:bytes(NINTH[v] for v in z)])
    sysm=masks(FULL,zip(*column))
    key={}
    allowed=defaultdict(list)
    for p in rows:
        t,u,v=(fft(p,k) for k in (0,1,2))
        check((t,u,v) not in key,"diagonal recovery")
        key[t,u,v]=p
        allowed[t,u].append(v)
    cache=[{c:sum(bits[v] for v in opts) for c,opts in allowed.items()} for bits in sysm]
    return mrep,urep,column,key,cache


def diagonal_cases(mrep,urep,column,key,cache):
    for m,wm in mrep:
        for u,wu in urep:
            z=(1<<FULL)-1
            for i in I:
                z&=cache[i].get((m[i],u[i]),0)
                if not z:
                    break
            for j in indices(z):
                v=column[j]
                p=b"".join(key[m[i],u[i],v[i]] for i in I)
                yield p,wm*wu


def profile_masks(rows):
    seq=pure_shifts(False)
    opts=[bytes(CODE[x]+9*CODE[y] for x,y in zip(a,b)) for a,b in product(seq,repeat=2)]
    check(len(opts)==len(set(opts))==40000,"joint shifts")
    table=masks(len(opts),zip(*opts))
    return opts,[{p:sum(m[c] for c in tab) for p,tab in rows.items()} for m in table]


def counts(p,rows,opts,table):
    r=[p[5*i:5*i+5] for i in I]
    z=(1<<len(opts))-1
    for i in I:
        z&=table[i][r[i]]
    d=[rows[v] for v in r]
    n=[z.bit_count()]+[0]*6
    found=[]
    for j in indices(z):
        c=opts[j]
        for cols in product(*(t[k] for t,k in zip(d,c))):
            n[1]+=1
            for k in range(4):
                if total(col[k] for col in cols) not in ALPH:
                    break
                n[2+k]+=1
            else:
                if all(fft([col[k] for col in cols],t) in ALPH
                       for t in (1,2,3,4) for k in range(4)):
                    n[6]+=1
                    found.append([list(c),[list(col) for col in cols]])
    return n,found


def checks():
    check(len(ALPH)==10 and set(ALPH)=={MUL[a][b] for a in (ETA,NEG[ETA]) for b in W},
          "ten roots")
    check(len(SQUARE)==5 and SQUARE&set(MUL[A][x] for x in SQUARE)=={0},"square classes")
    for a in range(5):
        v=bytes(ETA if i==a else 0 for i in I)
        check(all(fft(v,k) in ALPH for k in I),"positive spike")
        check(fft(bytes([1 if i==a else 0 for i in I]),0) not in ALPH,"negative spike")
    for k in range(10):
        b=(1<<k)|(1<<(k+100))|(1<<(k+90000))
        check(list(indices(b))==[k,k+100,k+90000],"set-bit extraction")


def compute(verbose=False):
    field_checks()
    checks()
    rows=make_rows()
    m,u,col,key,cache=diag_data(rows)
    opts,table=profile_masks(rows)
    if verbose:
        print("representatives",len(m),len(u),file=sys.stderr,flush=True)
    records=[]
    hist=Counter()
    for i,(p,mass) in enumerate(diagonal_cases(m,u,col,key,cache)):
        n,found=counts(p,rows,opts,table)
        hist[mass]+=1
        if verbose and (i%2000==0 or n[-1]):
            print("diagonal",i,n,file=sys.stderr,flush=True)
        records.append([list(p),mass,n,found])
    check(len(records)==len(set(bytes(r[0]) for r in records)),"diagonal duplicates")
    def report(reps):
        return sorted([a,b] for a,b in Counter(n for v,n in reps).items())
    return dict(nonsquare=A,letters=list(ALPH),row_count=len(rows),blocks=9**5,
             shifts=len(opts),marginals=report(m),columns=report(u),
             mass=sum(r[1] for r in records),weights=sorted([a,b] for a,b in hist.items()),
             totals=[sum(r[2][j] for r in records) for j in range(7)],rows=records)


def tamper(c):
    raw=json.dumps(c,separators=(",",":"))
    for mode in ("duplicate","decimal","bool","nan","square","letter","catalog","shift",
                 "class","mass","p","weight","count","last","omit"):
        if mode=="duplicate":
            bad='{"rows":[],'+raw[1:]
        elif mode in ("decimal","bool","nan"):
            bad=raw.replace('"blocks":59049','"blocks":'+
                            {"decimal":"59049.0","bool":"false","nan":"NaN"}[mode],1)
        else:
            q=json.loads(raw)
            if mode=="square":q["nonsquare"]=1
            if mode=="letter":q["letters"][0]^=1
            if mode=="catalog":q["row_count"]-=1
            if mode=="shift":q["shifts"]+=1
            if mode=="class":q["columns"].pop()
            if mode=="mass":q["mass"]+=1
            if mode=="p":q["rows"][0][0][0]^=1
            if mode=="weight":q["rows"][1][1]+=1
            if mode=="count":q["rows"][-1][2][1]+=1
            if mode=="last":q["totals"][-1]+=1
            if mode=="omit":q["rows"].pop()
            bad=json.dumps(q,separators=(",",":"))
        check(raw!=bad,"tamper setup")
        try:
            verify(bad,c)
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
    dest=ROOT/"symmetric9.json"
    result=compute(args.verbose)
    if args.generate:
        dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
    verify(dest.read_text(),result)
    print("nonsquare",A,"row diagonals",result["row_count"],"blocks",result["blocks"])
    print("marginals",result["marginals"],"columns",result["columns"])
    print("weights",result["weights"],"diagonals",len(result["rows"]),"mass",result["mass"])
    print("totals",result["totals"])
    if args.tamper:
        tamper(result)
    print("VERIFIED symmetric F9 independent principal block counts")
