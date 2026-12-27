#!/usr/bin/env python3
"""Leading support classification with a transposed single reflection."""
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
import argparse
import json
from local3 import I,check,field_checks
from negation3 import G,REPS,add,bits,positions,allowed_ends
from reflection_rows import forbidden
from reflection_diag import mixed_data
from pole3 import verify

ROOT=Path(__file__).resolve().parent


def mirror(t):
    return 5*(t//5)+(-t)%5


def classes():
    move=[]
    for a,b,c in [(2,1,0),(1,2,0),(1,1,1)]:
        move.append([((i//5*a+c)%5)*5+(b*i%5) for i in G])
    seen=set()
    out=[]
    choices=[bits(q for q in x if q) for x in product((0,1,4),(0,2,3))]
    for value in product(choices,repeat=5):
        t=sum(s<<(i*5) for i,s in enumerate(value))
        if not t or t in seen:
            continue
        todo=[t]
        seen.add(t)
        for z in todo:
            for s in move:
                nxt=bits(s[i] for i in positions(z))
                if nxt not in seen:
                    seen.add(nxt)
                    todo.append(nxt)
        out.append((positions(t),len(todo)))
    check(len(out)==802 and sum(n for a,n in out)==len(seen)==9**5-1,"endpoint classes")
    return out


@lru_cache(None)
def possible(E):
    # Only used for zero horizontal shift and a nonzero vertical shift.
    src=bits(E)
    for row in forbidden():
        k,w=allowed_ends(E,row)
        if w==src:
            return True
    return False


def classify(A):
    check(not any(mirror(q) in A for q in A),"overlap")
    f=[tuple(i for i in A if mirror(add(i,d)) in A) for d in G]
    for d,E in enumerate(f):
        if len(E)==1:
            return [0,d,E[0]]
    for d in range(1,25):
        e=mirror(d)
        if not f[d] or not f[e]:
            continue
        a,b=(len({i//5 for i in f[z]}) for z in (d,e))
        if a+b<7:
            return [1,d,a,b]
    for d in range(5,25,5):
        if f[d] and not possible(f[d]):
            return [2,d,list(f[d])]
    cols=Counter(i%5 for i in A)
    check(1<=len(cols)<=2,"at most two columns")
    for s,num in cols.items():
        check(s and (-s)%5 not in cols and num>=4,"column cover")
        d=(-2*s)%5
        check(set(f[d])=={i for i in A if i%5==s},"single column")
    return [3,sorted([s,num] for s,num in cols.items())]


def diagonal():
    cases=mixed_data()
    singles=[]
    sizes=Counter()
    for j,(p,n) in enumerate(cases):
        smallest=25
        for d in REPS:
            a=[i for i in G if p[i] and p[add(i,d)]]
            smallest=min(smallest,len(a))
            if len(a)==1:
                x=a[0]
                y=add(x,d)
                check(x%5==0 or y%5==0,"singleton misses fixed column")
                singles.append([j,list(p),d,x,y])
        sizes[smallest]+=1
    check(sizes[1]==1 and len(singles)==2,"singleton profiles")
    return dict(minima=sorted([m,n] for m,n in sizes.items()),singles=singles)


def compute():
    field_checks()
    rows=[[A,n,classify(A)] for A,n in classes()]
    count=Counter(r[2][0] for r in rows)
    final=[r for r in rows if r[2][0]==3]
    check(count=={0:755,1:40,2:1,3:6},"terminal counts")
    return dict(diagonal=diagonal(),total=59048,counts=[count[i] for i in range(4)],
                final=final,cases=rows)


def controls(c):
    raw=json.dumps(c)
    for key in ("duplicate","float","nan","bool","minimum","singleton","endpoint","weight",
                "rank","terminal","count","omit"):
        q=json.loads(raw)
        if key=="duplicate":
            bad='{"total":0,'+raw[1:]
        elif key in ("float","nan","bool"):
            bad=raw.replace('"total": 59048','"total": '+{"float":"59048.0","bool":"true","nan":"NaN"}[key],1)
        else:
            if key=="minimum":q["diagonal"]["minima"].pop()
            if key=="singleton":q["diagonal"]["singles"][0][-1]=999
            if key=="endpoint":q["cases"][0][0][0]=0
            if key=="weight":q["cases"][1][1]-=1
            if key=="rank":next(v[2] for v in q["cases"] if v[2][0]==2)[0]=3
            if key=="terminal":q["final"][0][2][1][0][1]=3
            if key=="count":q["counts"][1]+=1
            if key=="omit":q["cases"].pop()
            bad=json.dumps(q)
        check(raw!=bad,"tamper setup")
        try:
            verify(bad,c)
        except ValueError as err:
            print("REJECT",key,err)
        else:
            raise RuntimeError(key)
    check(not possible((0,)),"singleton spectrum")
    check(possible((0,5,10,15,20)),"single full column")
    check(classify((1,))[0]==0,"singleton witness")
    print("CONTROL two opposite Fourier tests and one singleton")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    dest=ROOT/"transpose_geometry.json"
    result=compute()
    if args.generate:
        dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
    verify(dest.read_text(),result)
    print("endpoint classes",len(result["cases"]),"counts",result["counts"])
    print("terminal sizes",[len(a) for a,n,r in result["final"]])
    print("diagonal singleton witnesses",result["diagonal"]["singles"])
    if args.tamper:
        controls(result)
    print("VERIFIED transposed reflection endpoint cover")
