#!/usr/bin/env python3
"""Pure-modulation cover for f(i,s)=(i+1,s+i) at a ternary prime."""
from collections import Counter
from itertools import product
from pathlib import Path
import argparse
import json
from local3 import ADD,MUL,ROOTS,I,total,check,field_checks
from shear_diag import field_columns,marginals,ft,inv,Field
from pole3 import verify

ROOT=Path(__file__).resolve().parent
U=tuple(i*(i-1)//2%5 for i in I)


def chirp(u):
    # Pass from h=sum L_i u_i to the basis delta_(-l), then solve
    # v_l=sum_j X_j w^U(j-l) by the conjugate transpose matrix / 5.
    v=bytes(ft(u,-l) for l in I)
    x=bytes(MUL[2][total(ROOTS[-U[(j-l)%5]%5][v[l]] for l in I)] for j in I)
    check(all(v[l]==total(ROOTS[U[(j-l)%5]][x[j]] for j in I) for l in I),
          "inverse chirp")
    return x


def physical(B,m,x):
    # q_(s,j) are in F3. Column j has sum m_j and first Fourier value x_j.
    q=[]
    for j in I:
        a=x[j]
        b=MUL[MUL[a][a]][a]
        c=MUL[MUL[b][b]][b]
        d=MUL[MUL[c][c]][c]
        h=bytes((m[j],a,d,b,c))
        v=inv(h)
        check(max(v)<3 and ft(v,0)==m[j] and ft(v,1)==a,"F3 coefficients")
        q.append(v)
    return bytes(B.index[bytes(row[s] for row in q)] for s in I)


def grid(B,p):
    return bytes(B.orbits[p[(s-U[i])%5]][i] for i,s in product(I,repeat=2))


def control(B,p):
    z=grid(B,p)
    check(B.sum5(z)==1,"trace")
    for i,s in product(I,repeat=2):
        check(B.cube[z[5*i+s]]==z[5*((i+1)%5)+(s+i)%5],"shear")
    for a,b in product(I,repeat=2):
        w=B.sum5(B.mul[z[5*i+s]][z[5*((i+a)%5)+(s+b)%5]] for i,s in product(I,repeat=2))
        check(w==(1 if a==0 and b==0 else 2),"physical autocorrelation")


def compute():
    field_checks()
    B=Field()
    margs=set(marginals(1))
    check(all(max(m)<3 for m in margs),"rational marginals")
    M=[]
    for m in sorted(margs):
        orbit={m[j:]+m[:j] for j in I}
        check(len(orbit)==5 and orbit<=margs,"marginal translations")
        if min(orbit)==m:
            M.append(m)
    cols=set(field_columns(B))
    X=[]
    done=set()
    for u in sorted(cols):
        if u in done:
            continue
        orbit={bytes(ROOTS[k][x] for x in u) for k in I}
        check(len(orbit)==5 and orbit<=cols and not orbit&done,"horizontal orbit")
        done.update(orbit)
        X.append(chirp(u))
    check(len(M)==2 and len(X)==len(set(X))==11810 and done==cols,"cover")
    out=[]
    seen=set()
    for j,(m,x) in enumerate(product(M,X)):
        p=physical(B,m,x)
        if j%71==0 or 0 in p:
            control(B,p)
        # Powers of f and horizontal translations on the physical row.
        # At i=0, f^a induces p -> tau^a(p); f^a takes that row to (a,U_a+s).
        for a in I:
            r=bytes(B.orbits[v][a] for v in p)
            for b in I:
                t=r[b:]+r[:b]
                check(t not in seen,"disjoint orbits")
                seen.add(t)
        out.append(p)
    check(len(seen)==590500 and len(out)==23620,"all physical arrays")
    counts=Counter(p.count(0) for p in out)
    return dict(chirp=list(U),mass=len(seen),marginal=[list(m) for m in M],columns=len(X),
                zeros=sorted([a,b] for a,b in counts.items()),rows=[list(p) for p in sorted(out)])


def tamper(c):
    raw=json.dumps(c)
    for name in ("duplicate","decimal","nan","boolean","curve","mass","marginal","row","count","drop"):
        q=json.loads(raw)
        if name=="duplicate":bad='{"rows":[],'+raw[1:]
        elif name in ("decimal","nan","boolean"):
            bad=raw.replace('"mass": 590500','"mass": '+{"decimal":"590500.0","nan":"NaN","boolean":"true"}[name])
        else:
            if name=="curve":q["chirp"][3]^=1
            if name=="mass":q["mass"]+=1
            if name=="marginal":q["marginal"][0][2]^=1
            if name=="row":q["rows"][13][1]^=1
            if name=="count":q["zeros"][0][1]+=1
            if name=="drop":q["rows"].pop()
            bad=json.dumps(q)
        check(raw!=bad,"tamper insertion")
        try:verify(bad,c)
        except ValueError as err:print("REJECT",name,err)
        else:raise ValueError(name)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--tamper",action="store_true")
    cli.add_argument("--generate",action="store_true")
    args=cli.parse_args()
    dest=ROOT/"affine_shear.json"
    out=compute()
    if args.generate:
        dest.write_text(json.dumps(out,separators=(",",":"))+"\n")
    verify(dest.read_text(),out)
    print("marginals",out["marginal"],"columns",out["columns"],"mass",out["mass"])
    print("representatives",len(out["rows"]),"zero counts",out["zeros"])
    if args.tamper:tamper(out)
    print("VERIFIED fixed-point-free affine shear diagonal cover")
