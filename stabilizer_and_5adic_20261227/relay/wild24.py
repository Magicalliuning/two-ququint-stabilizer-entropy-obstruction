#!/usr/bin/env python3
"""Independent order-three inertia and degree-24 Frobenius at 3.
Use a 9-dimensional fixed space of the wild generator. Descend the
normalized factors using ternary linear algebra. Evaluate the two
opposite-axis norm equations on F3^16 by exact bit sets.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
import argparse
import json
import sys
from inertia3 import NEG,ADD,MUL,field_checks,check,W,I,DIG,KAPPA,CUBE,total,difference,pair_mask
from inertia_ternary import prod,plus,cube,exp,PAIRS
from inertia_inverted import mat,apply,T,weil
from inertia_exchange import scale,dual,ID,inverse,dot
from inertia_scalar import G,ORIGIN,UNIT
from pole3 import verify

ROOT=Path(__file__).resolve().parent
IDX=range(25)
F=range(3)
E=range(81)
J=range(9)
ONE=(1,0,0)
ZERO=(0,0,0)
TWO=(2,0,0)
NEG8=[prod(2,a) for a in range(6561)]
INV=[next((b for b in E if MUL[a][b]==1),0) for a in E]


def sum24(seq):
    s=t=u=0
    for a,b,c in seq:
        s=plus(s,a)
        t=plus(t,b)
        u=plus(u,c)
    return s,t,u


def mul24(x,y):
    a,b,c=x
    d,e,f=y
    v=plus(prod(b,f),prod(c,e))
    u=prod(c,f)
    return (plus(prod(a,d),v),plus(plus(prod(a,e),prod(b,d)),plus(v,u)),
            plus(plus(prod(a,f),prod(c,d)),plus(prod(b,e),u)))


def scalar(c,x):
    return tuple(prod(c,v) for v in x)


def cube24(x):
    a,b,c=map(cube,x)
    return (plus(a,plus(b,c)),plus(b,NEG8[c]),c)


def bar24(x):
    # 3^12 fixes rho and raises F(3^8) coefficients to 3^4.
    return tuple(a+81*NEG[b] for a,b in (PAIRS[x0] for x0 in x))


def digits(x):
    return bytes(d for t in x for v in PAIRS[t] for d in DIG[v])


def unit(i):
    a=[0,0,0]
    a[i//8]=3**(i%8)
    return tuple(a)


BASIS=[unit(i) for i in range(24)]


def unvec(q):
    return tuple(sum(q[j+i]*3**i for i in range(8)) for j in (0,8,16))


def tensor(a,b,swap=False):
    return [bytes(MUL[a[5*i+(y if swap else x)]][b[5*j+(x if swap else y)]] for x,y in G)
            for i,j in G]


def trans(A):
    return [bytes(c) for c in zip(*A)]


def matvec(A,x):
    return bytes(total(MUL[u][v] for u,v in zip(row,x)) for row in A)


def dot81(x,y):
    return total(MUL[a][b] for a,b in zip(x,y))


def transpose_matrix(A):
    return A[0],A[2],A[1],A[3]


def kernel(A):
    H={}
    for i,raw in enumerate(A):
        r=list(raw)
        r[i]=ADD[r[i]][2]
        for k in sorted(H):
            if r[k]:
                a=NEG[r[k]]
                r=[ADD[u][MUL[a][v]] for u,v in zip(r,H[k])]
        if not any(r):continue
        j=next(k for k,v in enumerate(r) if v)
        c=INV[r[j]]
        H[j]=[MUL[c][v] for v in r]
    free=[j for j in IDX if j not in H]
    out=[]
    for i in free:
        w=bytearray(25)
        w[i]=1
        for j in sorted(H,reverse=True):
            w[j]=NEG[dot81(H[j],w)]
        check(matvec(A,w)==w,"fixed vector")
        out.append(bytes(w))
    check(len(free)==9,"dimension nine")
    return out,free


def fixed_spaces():
    E0=weil()
    U=bytes(ADD[v][int(i%6==0)] for i,v in enumerate(E0))
    M=tensor(U,U)
    X=kernel(M)
    Y=kernel(trans(M))
    pair=[[dot81(x,y) for y in Y[0]] for x in X[0]]
    s,t=next((i,j) for i,j in product(J,repeat=2) if pair[i][j])
    a=bytes(q[t] for q in pair)
    b=bytes(MUL[v][INV[pair[s][t]]] for v in pair[s])
    check(all(pair[i][j]==MUL[a[i]][b[j]] for i,j in product(J,repeat=2)),"rank-one pairing")
    return [(X[0],X[1],a),(Y[0],Y[1],b)]


def det(A):
    return (A[0]*A[3]-A[1]*A[2])%5


def cases(eps,swap):
    m=3*eps%5
    mats=[a for a in product(I,repeat=4) if det(a)==m]
    cent=[a for a in mats if mat(a,T)==mat(T,a)]
    anti=[a for a in mats if mat(a,T)==mat(inverse(T),a)]
    check(len(cent)==len(anti)==6,"normalizer count")
    root=next(a for a in cent if mat(a,a)==scale(-m,ID))
    out=[]
    if not swap:
        for i,j in product((1,-1),repeat=2):
            out.append((scale(i,root),scale(j,mat(root,T))))
    else:
        C=anti[0]
        for s,R in product((2,3),(T,mat(T,T))):
            D=mat(inverse(C),scale(s,R))
            check(D in anti,"other swapping block")
            out.append((C,D))
    return out


def weil_matrix(S):
    a,b,c,d=S
    check(det(S)==1 and b,"nonsingular Fourier kernel")
    U=bytes(W[((d*x*x-2*x*y+a*y*y)*pow(2*b,-1,5))%5] for x,y in G)
    for u,v in G:
        r,s=apply(S,(u,v))
        check(all(MUL[W[v*(y+3*u)%5]][U[5*x+(y+u)%5]]==
                  MUL[W[s*(x-3*r)%5]][U[5*((x-r)%5)+y]] for x,y in G),"conjugacy")
    return U


def transform(spaces,eps,swap,A,B):
    # Strip the transpose and coefficient-Frobenius label matrices first.
    L=(eps%5,0,0,2)
    U=tensor(weil_matrix(mat(A,L)),weil_matrix(mat(B,L)),swap)
    V=[bytes(pow81[x] for x in row) for row in U]
    check(all(dot81(a,b)==int(i==j) for i,a in enumerate(U) for j,b in enumerate(V)),"inverse dual")
    acts=[]
    norms=[]
    for side,Z in enumerate((U,V)):
        src=side if eps==1 else 1-side
        base,free,lin=spaces[side]
        cols=[]
        for x in spaces[src][0]:
            w=matvec(Z,bytes(CUBE[a] for a in x))
            z=bytes(w[i] for i in free)
            check(matvec(trans(base),z)==w,"intertwined fixed space")
            cols.append(z)
        h=bytes(dot81(lin,z) for z in cols)
        g=bytes(CUBE[u] for u in spaces[src][2])
        i=next(i for i,v in enumerate(g) if v)
        s=MUL[h[i]][INV[g[i]]]
        check(s and all(MUL[s][a]==b for a,b in zip(g,h)),"normalization")
        acts.append([bytes(MUL[x][INV[s]] for x in z) for z in cols])
        norms.append(s)
    check(MUL[norms[0]][norms[1]]==1,"dual scales")
    return acts,norms


pow81=[CUBE[CUBE[x]] for x in E]


def solve(cols,target):
    size=len(cols)
    mask=(1<<size)-1
    H={}
    for row in zip(*cols,target):
        p,n=pair_mask(row)
        while (p|n)&mask:
            bit=(p|n)&-(p|n)
            if n&bit:p,n=n,p
            if bit not in H:
                H[bit]=(p,n)
                break
            p,n=difference(p,n,*H[bit])
        else:check(not(p|n),"inconsistent")
    free=[1<<j for j in range(size) if 1<<j not in H]
    check(len(free)==16,"normalized dimension "+str(len(free)))
    out=[]
    for bit in [0]+free:
        p,n=bit,0 if bit else (1<<size)
        for k in sorted(H,reverse=True):
            a,b=H[k]
            v=(((a&p)|(b&n)).bit_count()-((b&p)|(a&n)).bit_count())%3
            if v==1:n|=k
            if v==2:p|=k
        row=bytes(((p>>i&1)+2*(n>>i&1)) for i in range(size))
        out.append([unvec(row[i:i+24]) for i in range(0,size,24)])
    return out


def descend(spaces,acts,eps):
    # Equations are x-A*y^3=0 (or x-A*x^3=0) plus the two
    # rank-one linear normalizations of the trace.
    cols=[]
    for side,k,v in product((0,1),J,BASIS):
        dest=side if eps==1 else 1-side
        im=acts[dest][k]
        c=cube24(v)
        row=[ZERO]*20
        row[9*side+k]=v
        row[18+side]=scalar(spaces[side][2][k],v)
        for j in J:
            l=dest*9+j
            row[l]=sum24([row[l],scalar(NEG[im[j]],c)])
        cols.append(b"".join(map(digits,row)))
    rows=solve(cols,bytes(18*24)+digits(ONE)*2)
    def dot24(a,v):
        return sum24(scalar(c,q) for c,q in zip(a,v))
    out=[]
    for i,u in enumerate(rows):
        rep=[]
        for j in (0,1):
            k=j if eps==1 else 1-j
            v=u[9*j:9*j+9]
            r=list(map(cube24,u[9*k:9*k+9]))
            check([dot24(t,r) for t in trans(acts[j])]==v,"descent")
            check(dot24(spaces[j][2],v)==(ZERO if i else ONE),"affine chart")
            rep.append([dot24(t,v) for t in trans(spaces[j][0])])
        out.append(rep)
    return out


def read(rows,a,b):
    # Vector-valued quadratic polynomial in sixteen ternary variables.
    p,q=a
    u,v=b
    perm=[(5*((i+p)%5)+(j+u)%5,W[(q*(i+3*p)+v*(j+3*u))%5]) for i,j in G]
    def crossed(x,y):
        return sum24(scalar(c,mul24(t,y[j])) for t,(j,c) in zip(x,perm))
    n=len(rows)
    terms=[]
    for i in range(n):
        for j in range(i,n):
            x=crossed(rows[i][0],rows[j][1])
            if i!=j:x=sum24([x,crossed(rows[j][0],rows[i][1])])
            terms.append((i,j,x))
    return terms

Z=(0,0)
SIZE=6561
ALL=(1<<SIZE)-1


def addpair(a,b):
    return difference(a[0],a[1],b[1],b[0])


def mulpair(a,b):
    p,n=a
    q,r=b
    return (p&q)|(n&r),(p&r)|(n&q)


def vec(i):
    return [(i//3**k)%3 for k in range(8)]


def smul(a,x):
    return x if a==1 else (x[1],x[0]) if a==2 else Z


@lru_cache(None)
def tables():
    variables=[(ALL,0)]+[pair_mask(tuple((j//(3**k))%3 for j in range(SIZE))) for k in range(8)]
    norms=[]
    for i in range(8):
        for j in range(i,8):
            a,b=3**i,3**j
            y=prod(a,bar24((b,0,0))[0])
            if i!=j:y=plus(y,prod(b,bar24((a,0,0))[0]))
            check(y<81,"norm projection")
            if y:norms.append((i,j,DIG[y]))
    check(len(norms)==20,"norm terms")
    return variables,norms


def carry(k):
    n=0
    while k%3==0:
        k//=3
        n+=1
    return n


def shift_const(p,n,a):
    if a==1:return ALL^(p|n),p
    if a==2:return n,ALL^(p|n)
    return p,n


def evaluate(terms,x):
    return sum24(scalar((x[i]*x[j])%3,q) for i,j,q in terms if x[i] and x[j])


class Axis:
    def __init__(self,terms):
        var,norms=tables()
        n=range(8)
        self.terms=terms
        self.row=[Z]*8
        self.pure=[Z]*8
        increments=[[Z]*8 for i in n]
        for i,j,q in terms:
            check(q[1:]==(0,0),"axis over octic field")
            if j<=8:
                target=self.pure
                factor=mulpair(var[i],var[j])
            elif not i or i>8:
                target=self.row
                factor=mulpair(var[0 if not i else i-8],var[j-8])
            else:
                target=increments[i-1]
                factor=var[j-8]
            for k,c in enumerate(digits(q)[:8]):
                if c:target[k]=addpair(target[k],smul(c,factor))
        for i in range(1,8):
            increments[i]=list(map(addpair,increments[i],increments[i-1]))
        self.inc=increments
        self.raw=[[(i,j,c[k]) for i,j,c in norms if c[k]] for k in range(4)]
        # x^2 - (2+w) y^2, x,y in F81.
        self.norms=norms
        self.index=-1

    def step(self,k):
        check(k==self.index+1,"row sequence")
        self.index=k
        if k:
            self.row=list(map(addpair,self.row,self.inc[carry(k)]))
        h=[shift_const(p,n,((a>>k)&1)+2*((b>>k)&1))
           for (p,n),(a,b) in zip(self.row,self.pure)]
        terms=[mulpair(h[i],h[j]) for i,j,c in self.norms]
        valid=ALL
        for j in range(4):
            p=n=0
            for z,(_,_,coeff) in zip(terms,self.norms):
                c=coeff[j]
                if not c:continue
                a,b=z if c==1 else (z[1],z[0])
                p,n=difference(p,n,b,a)
            valid&=n if not j else ALL^(p|n)
        return h,valid

    def control(self,k,h,mask):
        for a in (0,1,157,4022,6560,(k*53)%SIZE):
            z=evaluate(self.terms,[1]+vec(k)+vec(a))
            if any(z[1:]):raise RuntimeError("octic extension")
            check(z[0]==sum((((p>>a)&1)+2*((n>>a)&1))*3**j for j,(p,n) in enumerate(h)),
                  "literal partial readout")
            check((exp(z[0],82)==2)==bool(mask>>a&1),"literal norm")


def physical_values(rows,x):
    return [[sum24(scalar(x[j],u[s][i]) for j,u in enumerate(rows) if x[j])
             for i in IDX] for s in (0,1)]


def actual(vals,a,b):
    p,q=a
    u,v=b
    x,y=vals
    return sum24(scalar(W[(q*(i+3*p)+v*(j+3*u))%5],
                       mul24(x[5*i+j],y[5*((i+p)%5)+(j+u)%5])) for i,j in G)


def negpoint(a):
    return tuple(-v%5 for v in a)


def mixed(terms,pts,rows,verbose):
    # Direct 24-limb value comparison on the survivors of the two axes.
    coeff=[pair_mask(row) for row in zip(*(digits(v) for i,j,v in terms))]
    out=[]
    for j,(k,l) in enumerate(pts):
        x=[1]+vec(k)+vec(l)
        p,n=pair_mask(tuple(x[i]*x[t]%3 for i,t,_ in terms))
        q=unvec([(((p&a)|(n&b)).bit_count()-((p&b)|(n&a)).bit_count())%3 for a,b in coeff])
        if j<10 or j%137==0:
            check(q==evaluate(terms,x),"quadratic mixed")
            vals=physical_values(rows,x)
            check(actual(vals,ORIGIN,ORIGIN)==ONE and actual(vals,UNIT,UNIT)==q,"physical read")
            check(actual(vals,negpoint(UNIT),negpoint(UNIT))==bar24(q),"mixed opposition")
        if mul24(q,bar24(q))==TWO:out.append((k,l))
    return out


def case(spaces,eps,swap,A,B,trial,verbose):
    acts,norms=transform(spaces,eps,swap,A,B)
    rows=descend(spaces,acts,eps)
    first=(UNIT,ORIGIN)
    if swap:
        first_orbit={UNIT}
        for _ in range(12):first_orbit.update(apply(mat(A,B),x) for x in list(first_orbit))
        check(len(first_orbit)==12,"first axis orbit")
        second=(next(a for a in G if a!=ORIGIN and a not in first_orbit),ORIGIN)
    else:second=(ORIGIN,UNIT)
    one=Axis(read(rows,*first))
    two=Axis(read(rows,*second))
    cross=read(rows,UNIT,UNIT)
    pts=[]
    counts=[]
    for k in range(8 if trial else SIZE):
        h,v=one.step(k)
        w,z=two.step(k)
        if k<3 or k%241==0 or k==SIZE-1:
            one.control(k,h,v)
            two.control(k,w,z)
        ids=v&z
        counts.append([v.bit_count(),z.bit_count(),ids.bit_count()])
        while ids:
            low=ids&-ids
            ids-=low
            pts.append((k,low.bit_length()-1))
    if verbose:print("axes",eps,swap,A,B,len(pts),file=sys.stderr,flush=True)
    left=mixed(cross,pts,rows,verbose)
    hits=[]
    for k,l in left:
        vals=physical_values(rows,[1]+vec(k)+vec(l))
        if all(mul24(actual(vals,a,b),actual(vals,negpoint(a),negpoint(b)))==TWO
               for a,b in product(G,repeat=2) if (a,b)!=(ORIGIN,ORIGIN)):
            hits.append([k,l])
    hist=Counter(tuple(q) for q in counts)
    stats=[len(counts)*SIZE]+[sum(row[i] for row in counts) for i in range(3)]+[len(left),len(hits)]
    if verbose:print("case",eps,swap,A,B,stats,file=sys.stderr,flush=True)
    return dict(A=list(A),B=list(B),norms=norms,second=[list(t) for t in second],
                histogram=sorted([list(q),n] for q,n in hist.items()),
                passing=[list(q) for q in left],hits=hits,stats=stats)


def compute(eps,swap,trial,verbose):
    field_checks()
    spaces=fixed_spaces()
    for x in BASIS:
        z=x
        for _ in range(12):z=cube24(z)
        check(z==bar24(x) and bar24(z)==x,"field involution")
        check(cube24(x)==mul24(x,mul24(x,x)) and unvec(digits(x))==x,"field digits")
    results=[case(spaces,eps,swap,A,B,trial,verbose) for A,B in cases(eps,swap)]
    return dict(eps=eps,swap=swap,results=results,
                totals=[sum(t["stats"][i] for t in results) for i in range(6)])


def tamper(c):
    raw=json.dumps(c)
    for key in ("duplicate","decimal","nan","bool","case","swap","side","norm","hist","total","hit","omit"):
        q=json.loads(raw)
        if key=="duplicate":bad='{"eps":0,'+raw[1:]
        elif key in ("decimal","nan","bool"):bad='{"extra":'+{"decimal":"1.0","nan":"NaN","bool":"true"}[key]+','+raw[1:]
        else:
            if key=="case":q["results"][0]["A"][1]+=1
            if key=="swap":q["swap"]^=1
            if key=="side":q["eps"]*=-1
            if key=="norm":q["results"][1]["norms"][0]^=1
            if key=="hist":q["results"][1]["histogram"][0][1]+=1
            if key=="total":q["totals"][1]-=1
            if key=="hit":q["results"][0]["hits"].append([0,0])
            if key=="omit":q["results"].pop()
            bad=json.dumps(q)
        check(raw!=bad,"change")
        try:verify(bad,c)
        except ValueError:print("REJECT",key)
        else:raise RuntimeError(key)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    for key in ("generate","tamper","verbose","trial","negative","swap"):
        cli.add_argument("--"+key,action="store_true")
    args=cli.parse_args()
    out=compute(-1 if args.negative else 1,int(args.swap),args.trial,args.verbose)
    print("totals",out["totals"])
    if not args.trial:
        dest=ROOT/("wild24"+("_swap" if args.swap else "")+("_negative" if args.negative else "")+".json")
        if args.generate:dest.write_text(json.dumps(out,separators=(",",":"))+"\n")
        verify(dest.read_text(),out)
        if args.tamper:tamper(out)
        print("VERIFIED wild order-three inertia, residue degree 24")
