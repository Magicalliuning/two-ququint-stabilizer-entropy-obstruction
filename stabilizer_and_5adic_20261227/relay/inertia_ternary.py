#!/usr/bin/env python3
"""A single active order-three plane in ternary inertia.
Works for the 8 and 40 residue degrees. All constraints here are linear:
the possible leading blocks are annihilated by the active Weil operator
minus the identity on the left AND on the right.
"""
from itertools import product
from pathlib import Path
import argparse
import json
from local3 import W,MUL,ADD,NEG,I,total,power,check,field_checks
from inertia3 import inverse,forward,CUBE,KAPPA,DIG,pair_mask,extend
from inertia24 import traces,arrangements
from pole3 import verify

ROOT=Path(__file__).resolve().parent
K=KAPPA
D=range(6561)
PAIRS=tuple(divmod(j,81)[::-1] for j in D)


def prod(x,y):
    a,b=PAIRS[x]
    c,d=PAIRS[y]
    return ADD[MUL[a][c]][MUL[K][MUL[b][d]]]+81*ADD[MUL[a][d]][MUL[b][c]]


def plus(x,y):
    a,b=PAIRS[x]
    c,d=PAIRS[y]
    return ADD[a][c]+81*ADD[b][d]


def cube(x):
    a,b=PAIRS[x]
    return CUBE[a]+81*MUL[K][CUBE[b]]


def exp(x,n):
    y=1
    while n:
        if n&1:y=prod(y,x)
        n//=2
        x=prod(x,x)
    return y


def shift(e,b,z,n):
    d,v=z
    for j in range(n):
        d,v=(-3*e*v)%5,(d+b*v)%5
    return d,v


def matrix_product(x,y):
    return bytes(total(MUL[x[5*a+k]][y[5*k+c]] for k in I) for a,c in product(I,repeat=2))


def displacement(d,v):
    return bytes(W[(v*(j+3*d))%5] if (j+d)%5==i else 0 for i,j in product(I,repeat=2))


def weil(e,b):
    a,c=shift(e,b,(1,0),8)
    u,d=shift(e,b,(0,1),8)
    check((a*d-c*u)%5==1 and (a+d)%5==4 and u,"active order three")
    z=bytes(W[((d*x*x-2*x*y+a*y*y)*pow(2*u,-1,5))%5] for x,y in product(I,repeat=2))
    scalar=MUL[2][total(z[6*i] for i in I)]
    check(scalar,"Weil trace")
    U=bytes(MUL[power(scalar,79)][v] for v in z)
    identity=displacement(0,0)
    check(matrix_product(U,matrix_product(U,U))==identity and U!=identity,"Weil cube")
    for x in product(I,repeat=2):
        check(matrix_product(U,displacement(*x))==
              matrix_product(displacement(*shift(e,b,x,8)),U),"Weil conjugacy")
    E=bytes(ADD[x][NEG[y]] for x,y in zip(U,identity))
    return [a,u,c,d],E


def image(E,c):
    out=bytearray()
    for i in I:
        t=c[25*i:25*i+25]
        out+=matrix_product(E,t)
        out+=matrix_product(t,E)
    return out


def kernel(groups,E,index):
    selected=[groups[2*j+((index>>j)&1)] for j in (0,1)]
    rows=[]
    for orbit in selected:
        for k in range(8):
            x=3**k
            F={}
            for label in orbit:
                F[label]=x
                x=cube(x)
            check(x==3**k,"cube orbit")
            values=[]
            for j in range(2):
                Z={t:PAIRS[v][j] for t,v in F.items()}
                c=inverse(Z)
                check(all(forward(c,*a)==Z.get(a,0) for a in product(I,repeat=3)),"Fourier inverse")
                values+=image(E,c)
            rows.append(bytes(t for a in values for t in DIG[a]))
    H={}
    used=[]
    for i,q in enumerate(zip(*rows)):
        if any(q):
            h=extend(H,[pair_mask(q)],65535)
            if len(h)>len(H):used.append(i)
            H=h
            if len(H)==16:break
    return [index,len(H),used,[[k,p,n] for k,(p,n) in sorted(H.items())]]


def compute():
    field_checks()
    check(power(K,40)==2 and prod(81,81)==K,"quadratic extension")
    check(all(cube(x)==prod(x,prod(x,x)) for x in D),"field cubing")
    out=[]
    for e,r in product((1,-1),repeat=2):
        for b in traces(e):
            t,E=weil(e,b)
            groups=arrangements(e,r,b)
            rows=[kernel(groups,E,j) for j in range(4)]
            out.append([e,r,b,t,list(E),rows])
    return dict(kappa=K,cases=out,defects=[16-q[1] for data in out for q in data[-1]])


def tamper(c):
    raw=json.dumps(c)
    for key in ("duplicate","decimal","nan","boolean","scalar","weil","rank","pivot","defect","omit"):
        q=json.loads(raw)
        if key=="duplicate":bad='{"defects":[],'+raw[1:]
        elif key in ("decimal","nan","boolean"):bad='{"extra":'+{"decimal":"2.0","nan":"NaN","boolean":"true"}[key]+','+raw[1:]
        else:
            if key=="scalar":q["kappa"]+=1
            if key=="weil":q["cases"][0][4][1]^=1
            if key=="rank":q["cases"][2][-1][1][1]-=1
            if key=="pivot":q["cases"][1][-1][0][2][0]+=1
            if key=="defect":q["defects"][1]+=1
            if key=="omit":q["cases"].pop()
            bad=json.dumps(q)
        check(bad!=raw,"changed input")
        try:verify(bad,c)
        except ValueError:print("REJECT",key)
        else:raise RuntimeError(key)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    out=compute()
    dest=ROOT/"inertia_ternary.json"
    if args.generate:dest.write_text(json.dumps(out,separators=(",",":"))+"\n")
    verify(dest.read_text(),out)
    print("defects",out["defects"])
    if args.tamper:tamper(out)
    print("VERIFIED active order-three plane")
