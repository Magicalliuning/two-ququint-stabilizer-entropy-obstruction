#!/usr/bin/env python3
"""Characteristic-three rank-one blocks with M(-s,-t)=M(s,t)^3.

The search allows the five blocks to be independent. It uses a selected
row direction for each orbit of pure modulations, then intersects rank-one
catalogues with the full set of allowed pure row shifts. Only selected
additional necessary conditions are needed when the intersection is empty.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys
import argparse
import json

from local3 import (ADD,MUL,W,NEG,ETA,E,I,LINES,power,total,check,field_checks)
from pole3 import verify

ROOT=Path(__file__).resolve().parent
CUBE=bytes(power(a,3) for a in E)
TWIN=bytes([255]+[MUL[2][power(a,77)] for a in range(1,81)])
J=bytes(a for a in E if power(a,9)==a)
N=range(9)
K=range(81)
CODE={a:j for j,a in enumerate(J)}
POWER=bytes(CODE[CUBE[a]] for a in J)
G=[bytes(CODE[MUL[a][b]] for b in J) for a in J]
SITE=tuple((s//9,s%9) for s in K)


def trace_line(mark,t):
    # Frequency b,2b,-b,-2b. The four values are conjugate by cubing.
    u=MUL[1+(mark//5)][MUL[ETA][W[mark%5]]]
    a=1
    y=0
    for k in range(4):
        y=ADD[y][MUL[u][W[-a*t%5]]]
        u=CUBE[u]
        a=2*a%5
    check(y in J,"line descends to F9")
    return y


MARKS=[bytes(trace_line(q,t) for t in I) for q in range(10)]


def diag(key):
    return bytes(total([1]+[MARKS[q][(a*i+b*x)%5] for q,(a,b) in zip(key,LINES)])
                 for i in I for x in I)


def permutation(a,b,c,d):
    check((a*d-b*c)%5!=0,"linear map")
    out=[None]*6
    for n,(u,v) in enumerate(LINES):
        e,f=(u*a+v*c)%5,(u*b+v*d)%5
        k=f or e
        r=pow(k,-1,5)
        ix=LINES.index((e*r%5,f*r%5))
        out[ix]=(n,bytes(MARKS.index(bytes(line[k*i%5] for i in I)) for line in MARKS))
    check(None not in out,"permutation")
    return out


def move(t,maps):
    (a,A),(b,B),(c,C),(d,D),(e,E0),(f,F)=maps
    return bytes((A[t[a]],B[t[b]],C[t[c]],D[t[d]],E0[t[e]],F[t[f]]))


def pick(p):
    # Among six row directions, keep a convenient one (fewer free entries
    # on the two independent noncentral rows). This is a necessary test.
    rows=[]
    for a,b in LINES:
        c,d=(0,1) if a else (1,0)
        check((a*d-b*c)%5,"row basis")
        rows.append(bytes(p[5*((i*c+j*a)%5)+(i*d+j*b)%5] for i in I for j in I))
    return min(rows,key=lambda z:(z[5:15].count(0),-z[:5].count(0),z))


def test_diag(p):
    check(total(p)==1,"diagonal trace")
    check(all(p[(-i)%5*5+(-x)%5]==CUBE[p[5*i+x]] for i in I for x in I),"twisted diagonal")
    for a,b in LINES:
        h=total(MUL[p[5*i+x]][W[(a*i+b*x)%5]] for i in I for x in I)
        check(power(h,10)==2,"diagonal modulation")


def representatives():
    check(len(set(MARKS))==10,"line alphabet")
    gen=[permutation(2,0,0,1),permutation(0,1,1,0),permutation(1,0,1,1)]
    seen=set()
    data=[]
    for k in product(range(10),repeat=6):
        b=bytes(k)
        if b in seen:
            continue
        seen.add(b)
        acc=[b]
        for z in acc:
            for m in gen:
                q=move(z,m)
                if q not in seen:
                    seen.add(q)
                    acc.append(q)
        p=pick(diag(b))
        test_diag(p)
        data.append((p,len(acc)))
    check(len(seen)==10**6 and len(data)==len(set(p for p,_ in data))==2218,"orbit coverage")
    check(sum(n for _,n in data)==10**6,"total mass")
    return sorted(data)


def modulations():
    out=[]
    for a in J:
        if MUL[a][CUBE[a]]!=2:
            continue
        for b in range(1,81):
            c=TWIN[b]
            w=bytes((a,b,power(c,9),c,power(b,9)))
            check(all(MUL[CUBE[w[i]]][w[3*i%5]]==2 for i in I),"paired longitudinal readings")
            y=bytes(MUL[2][total(MUL[z][W[-t*i%5]] for t,z in enumerate(w))] for i in I)
            check(all(total(MUL[z][W[t*i%5]] for i,z in enumerate(y))==w[t] for t in I),"row inversion")
            out.append(bytes(CODE[z] for z in y))
    check(len(set(out))==len(out)==320,"longitudinal options")
    return out


def profiles():
    # At a row i record shifts +1,-1,+2,-2, except that row 0 needs
    # only +1,+2. Opposite rows determine the negative shifts by cubing.
    opts=modulations()
    table=[[] for _ in K]
    for a,b in product(opts,repeat=2):
        def pair(i):
            return a[i]+9*POWER[a[5-i]]+81*b[i]+729*POWER[b[5-i]]
        table[a[0]+9*b[0]].append((pair(1),pair(2)))
    check(sum(len(set(row)) for row in table)==102400,"pure shift options")
    return table


def central_factors(p):
    # The +- gauge identifies all fixed factors of a given nonzero row.
    P=[CODE[z] for z in p]
    row=[[s for s,(x,y) in enumerate(SITE) if G[x][y]==P[i] and (i or max(x,y)<3)]
         for i in range(3)]
    if not any(P):
        yield (0,0,0,0,0)
    for a,b,c in product(*row):
        r=(a,b,c)
        x=next((s//9 for s in r if s//9),0)
        if not x or J[x]>=NEG[J[x]] or not any(s%9 for s in r):
            continue
        def conjugate(s):
            return 9*POWER[s//9]+POWER[s%9]
        yield a,b,c,conjugate(c),conjugate(b)


def outside_factors(p):
    P=[CODE[z] for z in p]
    choices=[[s for s,(x,y) in enumerate(SITE) if G[x][y]==r] for r in P]
    if any(P):
        j=next(i for i in I if P[i])
        choices[j]=[9+P[j]]
        yield from product(*choices)
    else:
        yield (0,0,0,0,0)
        for j in I:
            prior=[N]*j
            for r in product(*prior,(9,),*choices[j+1:]):
                if any(s%9 for s in r):
                    yield r


@lru_cache(None)
def fft_tables():
    # L_s[a,b] encodes x_s y_{s+d} at base-nine position s.
    links=[[[9**i*G[a//9][b%9] for b in K] for a in K] for i in I]
    shift=bytearray(9**5)
    pos=[]
    neg=[]
    w1=[MUL[W[(s+3)%5]] for s in I]
    w3=[MUL[W[(3*s+4)%5]] for s in I]
    r1=[MUL[W[(-s-3)%5]] for s in I]
    r3=[MUL[W[(-3*s-4)%5]] for s in I]
    for t,digits in enumerate(product(J,repeat=5)):
        v=digits[::-1]
        shift[t]=CODE[total(v)]
        pos.append((total(m[x] for x,m in zip(v,w1)),total(m[x] for x,m in zip(v,w3))))
        neg.append((total(m[CUBE[x]] for x,m in zip(v,r1)),total(m[CUBE[x]] for x,m in zip(v,r3))))
    return links,bytes(shift),pos,neg


def catalog(p,center):
    # The coefficients of g_- are indexed by the same s as g_+:
    # x_{s+1}y_s, giving the conjugate row by cubing and negating s+1/2.
    links,Q,U,V=fft_tables()
    A,B,C,D,F=links
    add=ADD
    tab=[[] for _ in range(81 if center else 6561)]
    factors=central_factors(p) if center else outside_factors(p)
    for r in factors:
        a,b,c,d,e=r
        u=A[a][b]+B[b][c]+C[c][d]+D[d][e]+F[e][a]
        v=A[b][a]+B[c][b]+C[d][c]+D[e][d]+F[a][e]
        w=A[a][c]+B[b][d]+C[c][e]+D[d][a]+F[e][b]
        t=A[c][a]+B[d][b]+C[e][c]+D[a][d]+F[b][e]
        f,g=U[u]
        h,j=V[v]
        if center:
            check((f,g)==(h,j) and Q[v]==POWER[Q[u]] and Q[t]==POWER[Q[w]],"central twist")
            tab[Q[u]+9*Q[w]].append((f,g,r))
        else:
            code=Q[u]+9*Q[v]+81*Q[w]+729*Q[t]
            tab[code].append((add[f][h],add[g][j],f,g,h,j,r))
    return tab


def first_table(z):
    # Store a row only at the (partial f,partial g) which it completes
    # to (f_total)^3 g_total = 2.
    tab=[[None]*81 for _ in K]
    for r in z:
        x,y,_=r
        for i in K:
            f=ADD[i][x]
            if f:
                j=ADD[TWIN[f]][NEG[y]]
                if tab[i][j] is None:
                    tab[i][j]=[]
                tab[i][j].append(r)
    return tab


def center_data(p,opts):
    rows=catalog(p,True)
    return [(opts[i],len(r),first_table(r)) for i,r in enumerate(rows) if r]


def direct_factors(a,b,c):
    def conj(r):
        return tuple(POWER[r[-s%5]//9]*9+POWER[r[-s%5]%9] for s in I)
    return (a,b,c,conj(c),conj(b))


def direct_h(rows,d,t,k):
    return total(MUL[J[G[row[s]//9][row[(s+d)%5]%9]]][W[(i*t+k*(s+3*d))%5]]
                 for i,row in enumerate(rows) for s in I)


def terminal(p,f,g,h):
    # A literal final test. First compare all tests used in the fast loop.
    rows=direct_factors(f[-1],g[-1],h[-1])
    check(bytes(J[G[s//9][s%9]] for r in rows for s in r)==p,"recovered diagonal")
    for d in (1,2):
        for t in I:
            for k in I:
                a=direct_h(rows,d,t,k)
                b=direct_h(rows,-d,-t,-k)
                if MUL[a][b]!=2:
                    check(d==2 and k!=0,"fast filters mismatched")
                    return False
    return True


# In the first nonzero horizontal frequency test t=1. Use a fixed list of
# multiplication tables to avoid arithmetic in the inner loop.
ROOTS=[MUL[w] for w in W]
TESTS=[(ROOTS[t],ROOTS[-t%5],ROOTS[2*t%5],ROOTS[-2*t%5],
        ROOTS[3*t%5],ROOTS[-3*t%5],ROOTS[t],ROOTS[-t%5]) for t in range(1,5)]


def join(p,center,one,two):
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
                        for t,(A,B,C,D,E0,F,L,R) in enumerate(TESTS):
                            x=add[f[0]][add[add[A[g[2]]][B[g[4]]]][add[C[h[2]]][D[h[4]]]]]
                            y=add[f[1]][add[add[E0[g[3]]][F[g[5]]]][add[L[h[3]]][R[h[5]]]]]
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
                                if terminal(p,f,g,h):
                                    n7+=1
                                    found.append([list(r) for r in (f[-1],g[-1],h[-1])])
    return [n0,n1,n2,n3,n4,n5,n6,n7],found


def process(data,opts,verbose=False):
    prev=None
    result=[]
    for i,(p,mass) in enumerate(data):
        if p[:5]!=prev:
            prev=p[:5]
            center=center_data(prev,opts)
        one=catalog(p[5:10],False)
        two=catalog(p[10:15],False)
        counts,found=join(p,center,one,two)
        if verbose and (i%20==0 or found):
            print("row",i,"counts",counts,flush=True,file=sys.stderr)
        result.append([list(p),mass,counts,found])
    return result


def test_catalog():
    # All 29,283 fixed central blocks grouped by their diagonal.
    num=0
    for a in range(3):
        for b,c in product(J,repeat=2):
            p=bytes((a,b,c,CUBE[c],CUBE[b]))
            num+=sum(1 for r in central_factors(p))
    check(num==29283,"central block count")
    checks=0
    for index,p in enumerate((bytes(5),bytes((1,2,36,37,38)),bytes((0,0,2,0,74)))):
        tab=catalog(p,False)
        z=p.count(0)
        expected=1+(17**5-2*9**5+1)//8 if z==5 else (8**(5-z)*17**z)//8
        check(sum(map(len,tab))==expected,"outer block count")
        for j,rows in enumerate(tab):
            if j%37 or not rows:
                continue
            for rec in (rows[0],rows[-1]):
                r=rec[-1]
                zero=(0,0,0,0,0)
                R=direct_factors(zero,r,zero)
                check(bytes(J[G[t//9][t%9]] for t in r)==p,"literal row diagonal")
                u=0
                for k,d in enumerate((1,-1,2,-2)):
                    h=total(J[G[r[s]//9][r[(s+d)%5]%9]] for s in I)
                    u+=9**k*CODE[h]
                check(u==j,"literal shift")
                for t in I:
                    for k in (1,3):
                        q=2+(k==3)
                        x=ADD[ROOTS[t][rec[q]]][ROOTS[-t%5][rec[q+2]]]
                        check(x==direct_h(R,1,t,k),"literal conjugate frequencies")
                checks+=1
    check(checks>100,"catalog tests")
    return num,checks


def first_test():
    # Include a designed matching pair and every possible partial f,g.
    rows=[(1,2,None),(3,7,None),(1,2,None)]
    look=first_table(rows)
    for a,b in product(E,repeat=2):
        exact=[r for r in rows if MUL[CUBE[ADD[a][r[0]]]][ADD[b][r[1]]]==2]
        check((look[a][b] or [])==exact,"literal completion test")
    check(len(look[0][0])>=2,"matched spike")


def compute(verbose=False):
    field_checks()
    check(len(J)==9 and all(MUL[CUBE[x]][TWIN[x]]==2 for x in range(1,81)),"field checks")
    controls=test_catalog()
    first_test()
    opts=profiles()
    data=representatives()
    result=process(data,opts,verbose)
    totals=[sum(row[2][i] for row in result) for i in range(8)]
    return dict(controls=list(controls),orbits=sorted([s,m] for s,m in Counter(m for p,m in data).items()),
                profiles=sum(map(len,opts)),table=[len(t) for t in opts],total=totals,rows=result)


def tamper(result):
    raw=json.dumps(result)
    for mode in ("duplicate","float","boolean","nan","control","orbit","shift","class",
                 "diagonal","weight","raw","filter","final","omit"):
        q=json.loads(raw)
        if mode=="duplicate":
            bad='{"rows":[],'+raw[1:]
        elif mode in ("float","boolean","nan"):
            bad=raw.replace('"profiles": 102400','"profiles": '+{"float":"102400.0","boolean":"true","nan":"NaN"}[mode],1)
        else:
            if mode=="control":q["controls"][0]-=1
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
    dest=ROOT/"negation_lift.json"
    result=compute(args.verbose)
    if args.generate:
        dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
    verify(dest.read_text(),result)
    print("controls",result["controls"])
    print("orbits",result["orbits"],"profiles",result["profiles"])
    print("totals",result["total"])
    if args.tamper:
        tamper(result)
    print("VERIFIED negation twist, selected hyperplane counts in characteristic three")
