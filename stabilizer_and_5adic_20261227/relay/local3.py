#!/usr/bin/env python3
"""One hyperplane in characteristic three with F3-rational principal blocks.

All arithmetic is explicit. The table of candidates comes from rank <= 1
matrices of size 5 and all paired scalar readings, not from external data.
"""
from itertools import product
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
import argparse
import json

ROOT=Path(__file__).resolve().parent
I=range(5)
F=range(3)
E=range(81)
D=(1,-1,2,-2)
LINES=((1,0),(0,1),(1,1),(2,1),(3,1),(4,1))


def check(ok,msg):
    if not ok:
        raise ValueError(msg)


# E = F3[T] / (1+T+T^2+T^3+T^4). Integers 0..80 in base three.
DIGITS=[tuple((i//3**k)%3 for k in range(4)) for i in E]


def enc(c):
    return sum((x%3)*3**k for k,x in enumerate(c))


def times(a,b):
    h=[0]*5
    for i,x in enumerate(DIGITS[a]):
        for j,y in enumerate(DIGITS[b]):
            h[(i+j)%5]+=x*y
    return enc([x-h[4] for x in h[:4]])


ADD=[bytes(enc(x+y for x,y in zip(a,b)) for b in DIGITS) for a in DIGITS]
MUL=[bytes(times(a,b) for b in E) for a in E]
NEG=MUL[2]


def power(a,n):
    h=1
    for _ in range(n):
        h=MUL[h][a]
    return h


def total(values):
    s=0
    for x in values:
        s=ADD[s][x]
    return s


W=[power(3,j) for j in I]
ROOTS=[MUL[w] for w in W]
TWIN=bytes([255]+[MUL[2][power(a,71)] for a in range(1,81)])
TRACE=[total(power(a,j) for j in (1,3,9,27)) for a in E]
ETA=total((1,NEG[W[1]],NEG[W[4]]))
G=tuple(TRACE[MUL[ETA][a]] for a in W)


def field_checks():
    check(W==[1,3,9,27,80] and power(3,5)==1,"fifth roots")
    check(all(power(a,80)==1 and MUL[a][power(TWIN[a],9)]==2
              for a in range(1,81)),"paired powers")
    check(G==(0,2,1,1,2) and MUL[ETA][ETA]==2,"trace rule")
    sols={a for a in E if power(a,10)==2}
    check(sols=={MUL[s][MUL[ETA][u]] for s in (1,2) for u in W}
          and len(sols)==10,"ten choices")


def line_map(a,b,d):
    # Substitution (i,x) -> (a*i,b*i+d*x). The scale of a form
    # multiplies the trace character by its quadratic character.
    out=[None]*6
    for j,(u,v) in enumerate(LINES):
        A,B=(u*a+v*b)%5,v*d%5
        s=B or A
        m=pow(s,-1,5)
        k=LINES.index((A*m%5,B*m%5))
        conv=tuple((x*m%5)+5*((x//5+int(s in (2,3)))%2) for x in range(10))
        out[k]=(j,conv)
    check(None not in out,"line permutation")
    return out


def move(key,m):
    data=[conv[key[j]] for j,conv in m]
    u,v=data[0]%5,data[1]%5
    return tuple(5*(q//5)+(q-a*u-b*v)%5 for q,(a,b) in zip(data,LINES))


def marks_to_array(key):
    return bytes((1+sum((1 if q<5 else -1)*G[(a*i+b*x-q)%5]
                        for q,(a,b) in zip(key,LINES)))%3 for i in I for x in I)


def check_diag(p):
    check(sum(p)%3==1,"trace")
    for a,b in LINES:
        h=total(MUL[p[i*5+x]][W[(a*i+b*x)%5]] for i in I for x in I)
        check(power(h,10)==2,"representative modulation")


def representatives():
    maps=[line_map(2,0,1),line_map(1,0,2),line_map(1,1,1)]
    src=set(product((0,5),(0,5),range(10),range(10),range(10),range(10)))
    check(len(src)==40000,"translation normalization")
    out={}
    while src:
        start=src.pop()
        seen={start}
        todo=[start]
        while todo:
            key=todo.pop()
            for m in maps:
                h=move(key,m)
                if h not in seen:
                    check(h in src,"overlapping orbit")
                    src.remove(h)
                    seen.add(h)
                    todo.append(h)
        p=marks_to_array(min(seen))
        check_diag(p)
        check(p not in out,"duplicate")
        out[p]=25*len(seen)
    check(sum(out.values())==10**6 and len(out)==552,"orbit count")
    return sorted(out.items())


def translations():
    # Pure shifts in the row, all vertical characters. Rank is not used.
    V=list(product(F,repeat=5))
    pairs=[]
    for f,g in product(V,repeat=2):
        if sum(a*b for a,b in zip(f,g))%3!=2:
            continue
        if all(not sum(a*b for a,b in zip(f,g[d:]+g[:d]))%3 for d in range(1,5)):
            pairs.append(tuple(x+3*y for x,y in zip(f,g)))
    check(len(pairs)==160,"pure translations")
    opts=[tuple(a+9*b for a,b in zip(f,g)) for f,g in product(pairs,repeat=2)]
    masks=[[0]*81 for _ in I]
    for k,seq in enumerate(opts):
        for i,c in enumerate(seq):
            masks[i][c]|=1<<k
    return opts,masks


def rank_one_catalog():
    rays=[(0,)*i+(1,)+r for i in I for r in product(F,repeat=4-i)]
    rows=defaultdict(lambda:defaultdict(list))
    rows[bytes(5)][0].append((0,0,0,0))
    for x,y in product(rays,list(product(F,repeat=5))[1:]):
        diag=bytes(a*b%3 for a,b in zip(x,y))
        shifts=[]
        code=0
        for k,d in enumerate(D):
            v=[x[s]*y[(s+d)%5]%3 for s in I]
            code+=3**k*(sum(v)%3)
            shifts.append(total(MUL[z][W[(s+3*d)%5]] for s,z in enumerate(v)))
        rows[diag][code].append(tuple(shifts))
    out={p:{q:tuple(t) for q,t in o.items()} for p,o in rows.items()}
    check(len(out)==243 and sum(len(t) for d in out.values() for t in d.values())==29283,
          "rank one catalog")
    return out


@lru_cache(None)
def last_lookup(end):
    # Given partial sums A,B, a final row (f,g) must solve
    # B = TWIN(A+f)-g. Store exactly the admissible rows for each A,B.
    out=[]
    for a in E:
        table=defaultdict(list)
        add=ADD[a]
        for row in end:
            h=add[row[0]]
            if h:
                b=ADD[TWIN[h]][NEG[row[1]]]
                table[b].append(row)
        out.append(dict(table))
    return out


def satisfies(rows,order):
    for t in (1,2,3,4):
        mats=[ROOTS[j*t%5] for j in order]
        for k in (0,2):
            u=total(m[row[k]] for m,row in zip(mats,rows))
            v=total(m[row[k+1]] for m,row in zip(mats,rows))
            if TWIN[u]!=v:
                return False
    return True


def lift(lists,n):
    # Multiplication of the raw sizes counts all lifts before t=0.
    # Put the largest set last to avoid materializing its Cartesian product.
    rank=sorted(I,key=lambda j:len(lists[j]))
    a,b,c,d,e=(lists[j] for j in rank)
    L=len(a)*len(b)*len(c)*len(d)
    n[1]+=L*len(e)
    n[2]+=L
    lookup=last_lookup(e)
    add=ADD
    twin=TWIN
    for f,g,h,j in product(a,b,c,d):
        u=add[add[f[0]][g[0]]][add[h[0]][j[0]]]
        v=add[add[f[1]][g[1]]][add[h[1]][j[1]]]
        last=lookup[u].get(v)
        if last is None:
            continue
        n[3]+=len(last)
        w=add[add[f[2]][g[2]]][add[h[2]][j[2]]]
        z=add[add[f[3]][g[3]]][add[h[3]][j[3]]]
        for l in last:
            if twin[add[w][l[2]]]!=add[z][l[3]]:
                continue
            n[4]+=1
            if satisfies((f,g,h,j,l),rank):
                n[5]+=1


def combine(p,opts,masks,rows):
    d=[rows[p[5*i:5*i+5]] for i in I]
    q=(1<<len(opts))-1
    for i,g in enumerate(d):
        q&=sum(masks[i][c] for c in g)
    counts=[q.bit_count(),0,0,0,0,0]
    # Read a byte at a time, avoiding multiprecision per set bit.
    for index,z in enumerate(q.to_bytes((len(opts)+7)//8,"little")):
        while z:
            k=z&-z
            z-=k
            r=opts[8*index+k.bit_length()-1]
            lift([t[c] for t,c in zip(d,r)],counts)
    return counts


def compute(verbose=False):
    field_checks()
    orbs=representatives()
    opts,masks=translations()
    catalog=rank_one_catalog()
    counts=[]
    for i,(p,m) in enumerate(orbs):
        r=combine(p,opts,masks,catalog)
        counts.append(["".join(map(str,p)),m,r])
        if verbose and (i%50==0 or r[-1]):
            print("orbit",i,r,flush=True)
    totals=[sum(r[i] for _,_,r in counts) for i in range(6)]
    check(totals[-1]==0,"survivors "+str(totals))
    last_lookup.cache_clear()
    return dict(field=list(G),orbits=sorted([m,n] for m,n in Counter(s for _,s in orbs).items()),
                pure_pairs=160,rank_one_or_zero=29283,total=totals,rows=counts)


def verify(cert,result):
    check(json.dumps(cert,sort_keys=True)==json.dumps(result,sort_keys=True),"certificate mismatch")


def controls(cert,result):
    for name in ("field","orbits","pairs","catalog","profile","sum","terminal","omit"):
        q=json.loads(json.dumps(cert))
        if name=="field":
            q["field"][1]=1
        elif name=="orbits":
            q["orbits"].pop()
        elif name=="pairs":
            q["pure_pairs"]-=1
        elif name=="catalog":
            q["rank_one_or_zero"]-=1
        elif name=="profile":
            q["rows"][1][0]=q["rows"][0][0]
        elif name=="sum":
            q["total"][3]+=1
        elif name=="terminal":
            q["rows"][-1][2][-1]+=1
        else:
            q["rows"].pop()
        try:
            verify(q,result)
        except ValueError as reason:
            print("REJECT",name,reason)
        else:
            raise RuntimeError(name)
    # A Fourier spike in a synthetic row satisfies every tested pair.
    zero=(0,0,0,0)
    spike=(1,2,1,2)
    for j in I:
        n=[0]*6
        t=[(zero,) for _ in I]
        t[j]=(spike,)
        lift(t,n)
        check(n==[0,1,1,1,1,1],"positive spike")
        t[j]=((1,2,1,1),)
        n=[0]*6
        lift(t,n)
        check(n==[0,1,1,1,0,0],"negative spike")
    print("CONTROL five Fourier spikes kept and five mismatches rejected")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    cli.add_argument("--verbose",action="store_true")
    args=cli.parse_args()
    file=ROOT/"local3.json"
    result=compute(args.verbose)
    if args.generate:
        file.write_text(json.dumps(result,indent=2)+"\n")
    cert=json.loads(file.read_text())
    verify(cert,result)
    print("orbits",cert["orbits"],len(cert["rows"]))
    print("translation pairs",cert["pure_pairs"],"rank <= 1",cert["rank_one_or_zero"])
    print("totals",cert["total"])
    if args.tamper:
        controls(cert,result)
    print("VERIFIED characteristic three rational-block obstruction")
