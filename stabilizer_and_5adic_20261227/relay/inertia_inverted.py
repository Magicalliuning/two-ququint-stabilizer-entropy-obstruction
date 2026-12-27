#!/usr/bin/env python3
"""The order-eight normalizer inverting a single ternary inertia plane.
Each 24-point label orbit has one independent initial value in F(3^8).
"""
from itertools import product
from pathlib import Path
import argparse
import json
from inertia_ternary import (I,W,ADD,MUL,NEG,total,power,check,field_checks,verify,
                              displacement,matrix_product,kernel)
from inertia3 import NONZERO,opposite

ROOT=Path(__file__).resolve().parent
T=(0,4,1,4)


def apply(A,x):
    a,b,c,d=A
    u,v=x
    return ((a*u+b*v)%5,(c*u+d*v)%5)


def mat(A,B):
    a,b,c,d=B
    x,y=apply(A,(a,c))
    u,v=apply(A,(b,d))
    return x,u,y,v


def weil():
    a,b,c,d=T
    z=bytes(W[((d*i*i-2*i*j+a*j*j)*pow(2*b,-1,5))%5] for i,j in product(I,repeat=2))
    scale=MUL[2][total(z[6*i] for i in I)]
    check(scale,"projective scale")
    U=bytes(MUL[power(scale,79)][v] for v in z)
    identity=displacement(0,0)
    check(matrix_product(U,matrix_product(U,U))==identity and U!=identity,"cube")
    for x in product(I,repeat=2):
        check(matrix_product(U,displacement(*x))==matrix_product(displacement(*apply(T,x)),U),
              "intertwiner")
    return bytes(ADD[x][NEG[y]] for x,y in zip(U,identity))


def orbits(A,r):
    out=[]
    done=set()
    for start in sorted(NONZERO):
        if start in done:continue
        xy=start[:2]
        row=[]
        for _ in range(3):
            v=xy
            t=start[2]
            for i in range(8):
                row.append((*v,t))
                v=apply(A,v)
                t=3*r*t%5
            check(v==xy and t==start[2],"eight")
            xy=apply(T,xy)
        alt=[opposite(x) for x in row]
        check(len(set(row+alt))==48 and not(set(row+alt)&done),"disjoint")
        for j,v in enumerate(row):
            check((*apply(T,v[:2]),v[2]) in row[j%8::8],"inertia periodicity")
        done.update(row+alt)
        out.extend((row,alt))
    check(done==NONZERO and len(out)==4,"cover")
    return out


def compute():
    field_checks()
    E=weil()
    cases=[]
    for eps in (1,-1):
        selected=[A for A in product(I,repeat=4) if (A[0]*A[3]-A[1]*A[2])%5==3*eps%5
                  and mat(A,T)==mat(mat(T,T),A)]
        check(len(selected)==6,"six inverters")
        for A in selected:
            check(mat(A,A)==((-3*eps)%5,0,0,(-3*eps)%5),"scalar square")
            for r in (1,-1):
                groups=orbits(A,r)
                res=[kernel(groups,E,j) for j in range(4)]
                cases.append([eps,list(A),r,res])
    return dict(T=list(T),E=list(E),cases=cases,defects=[16-z[1] for a in cases for z in a[-1]])


def tamper(c):
    raw=json.dumps(c)
    for key in ("duplicate","float","nan","bool","companion","inverse","pivot","elim","defect","omit"):
        q=json.loads(raw)
        if key=="duplicate":bad='{"E":[],'+raw[1:]
        elif key in ("float","nan","bool"):bad='{"extra":'+{"float":"1.0","nan":"NaN","bool":"true"}[key]+','+raw[1:]
        else:
            if key=="companion":q["T"][0]^=1
            if key=="inverse":q["cases"][0][1][1]^=1
            if key=="pivot":q["cases"][0][-1][0][2][0]^=1
            if key=="elim":q["cases"][0][-1][0][3].pop()
            if key=="defect":q["defects"][0]+=1
            if key=="omit":q["cases"].pop()
            bad=json.dumps(q)
        check(raw!=bad,"changed")
        try:verify(bad,c)
        except ValueError:print("REJECT",key)
        else:raise RuntimeError(key)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    result=compute()
    dest=ROOT/"inertia_inverted.json"
    if args.generate:dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
    verify(dest.read_text(),result)
    v=result["defects"]
    print("matrix ranks",len(v),"kernel histogram",sorted([a,v.count(a)] for a in set(v)))
    if args.tamper:tamper(result)
    print("VERIFIED inverting action")
