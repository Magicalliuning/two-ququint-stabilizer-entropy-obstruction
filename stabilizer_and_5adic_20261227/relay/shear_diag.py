#!/usr/bin/env python3
"""Pure modulation orbits for a shear, optionally composed with parity."""
from collections import Counter
from itertools import product
from pathlib import Path
import argparse
import json
import sys
from local3 import I,E,ADD,MUL,NEG,ETA,W,ROOTS,total,power,check,field_checks
from cycle3 import Field
from negation_lift import J,CUBE
from pole3 import verify

ROOT=Path(__file__).resolve().parent
NINTH=bytes(power(a,9) for a in E)
BETA=ADD[W[1]][NEG[W[4]]]
DIGITS=(1,2,3,4)
NEGTRANS=NEG+bytes(175)


def ft(q,k):
    return total(ROOTS[(k*i)%5][v] for i,v in enumerate(q))


def inv(q):
    return bytes(MUL[2][ft(q,-s)] for s in I)


def field_columns(B):
    # F(3^20)=E10[beta], beta=w-w^-1, beta^2=eta-1.
    # The norm-one conic is parameterized by (t+beta)/(t-beta).
    # Its scalar multiple by eta has norm two to E10.
    z0=(0,0)
    eta=(0,1)
    beta2=(2,1)
    check(MUL[BETA][BETA]==ADD[ETA][2] and NINTH[BETA]==NEG[BETA],"quadratic direction")
    add=lambda x,y:(B.add[x[0]][y[0]],B.add[x[1]][y[1]])
    neg=lambda x:(B.neg[x[0]],B.neg[x[1]])
    mult=B.product9
    inv3=[None]+[B.mul[t].index(1) for t in range(1,243)]
    def reciprocal(t):
        a,b=t
        n=B.add[B.mul[a][a]][B.mul[b][b]]
        check(n!=0,"denominator")
        k=inv3[n]
        return (B.mul[a][k],B.neg[B.mul[b][k]])
    def coeff(x,y):
        q=B.norm9(x)
        z=B.norm9(y)
        v=bytes(ADD[a][MUL[BETA][b]] for a,b in zip(q,z))
        # v_j is the coefficient of delta[-j]; solve v_j=sum_i u_i w^(-ij).
        return bytes(MUL[2][ft(v,i)] for i in I)
    out=[coeff(eta,z0)]
    for t in product(range(243),repeat=2):
        tt=mult(t,t)
        factor=mult(eta,reciprocal(add(tt,neg(beta2))))
        x=mult(add(tt,beta2),factor)
        y=mult(add(t,t),factor)
        check(add(mult(x,x),neg(mult(beta2,mult(y,y))))==(2,0),"norm equation")
        out.append(coeff(x,y))
    check(len(set(out))==len(out)==59050,"all 59050 columns")
    return out


def marginals(r):
    out=[]
    for eps in (1,2):
        for j in I:
            v=MUL[eps][MUL[ETA][W[j]]]
            t=1
            h=[1]*5
            for _ in range(4):
                h[t]=v
                t=3*r*t%5
                v=CUBE[v]
            m=inv(h)
            check(all(ft(m,t)==h[t] for t in I),"marginal")
            check(all(CUBE[m[i]]==m[r*i%5] for i in I),"row pairing")
            out.append(m)
    check(len(set(out))==10,"marginal count")
    return out


def recover(m,u,r):
    a=[]
    for i in I:
        v=CUBE[u[r*i%5]] if r==-1 else CUBE[NINTH[u[i]]]
        q=inv((m[i],u[i],v,NINTH[v],NINTH[u[i]]))
        check(set(q)<=set(J),"coefficient field")
        a.append(q)
    check(all(CUBE[a[i][j]]==a[r*i%5][r*j%5] for i,j in product(I,repeat=2)),"twist")
    return b"".join(a)


def reps(B,r,verbose=False):
    margs=marginals(r)
    cols=field_columns(B)
    colset=set(cols)
    mset=set(margs)
    def scale(z):
        # Read q at (2i,2s); horizontal frequency becomes 3.
        return bytes(CUBE[z[2*i%5]] if r==1 else CUBE[NINTH[z[-2*i%5]]] for i in I)
    moves=[{z:scale(z) for z in cols},
           {z:bytes(ROOTS[i][a] for i,a in enumerate(z)) for z in cols}]
    if r==1:
        moves.append({z:bytes(ROOTS[1][a] for a in z) for z in cols})
    for op in moves:
        check(set(op.values())==colset,"column permutation")
    mmap={v:bytes(v[2*i%5] for i in I) for v in margs}
    check(set(mmap.values())==mset,"marginal permutation")
    seen=set()
    out=[]
    for m in margs:
        for u in cols:
            z=(m,u)
            if z in seen:
                continue
            seen.add(z)
            acc=[z]
            for x,y in acc:
                for j,op in enumerate(moves):
                    v=(mmap[x] if j==0 else x,op[y])
                    if v not in seen:
                        seen.add(v)
                        acc.append(v)
            p=recover(m,u,r)
            # Check the generators directly on each retained array.
            for j,op in enumerate(moves):
                q=recover(mmap[m] if j==0 else m,op[u],r)
                f=((lambda i,s:(2*i%5,2*s%5)),(lambda i,s:(i,(s-i)%5)),
                   (lambda i,s:(i,(s-1)%5)))[j]
                check(q==bytes(p[5*a+b] for a,b in (f(i,s) for i,s in product(I,repeat=2))),
                      "generator on coefficient rows")
            out.append((p,len(acc)))
        if verbose:
            print("marginal",list(m),"classes",len(out),file=sys.stderr,flush=True)
    check(len(seen)==sum(n for _,n in out)==590500,"mass")
    check(len(out)==len(set(p for p,m in out)),"distinct orbits")
    return sorted(out)


def check_direct(B,p,r):
    # Physical diagonal over E10. Reconstruct all 25 entries, then
    # test both Frobenius and the 24 translation autocorrelations.
    z=[]
    for i in I:
        row=p[5*i:5*i+5]
        if i:
            q=B.to9(bytes(row[i*j%5] for j in I))
            z.append([B.tau(q,s*pow(i,-1,5)) for s in I])
        else:
            z.append([B.ext_inv[v] for v in row])
    for i,s in product(I,repeat=2):
        a,b=z[i][s]
        check(z[r*i%5][r*(s+i)%5]==(B.cube[a],B.neg[B.cube[b]]),"Frobenius")
    for d,e in product(I,repeat=2):
        x=(0,0)
        for i,s in product(I,repeat=2):
            a,b=B.product9(z[i][s],z[(i+d)%5][(s+e)%5])
            x=B.add[x[0]][a],B.add[x[1]][b]
        check(x==((1 if d==e==0 else 2),0),"diagonal pairing")


def compute(r,verbose=False):
    field_checks()
    B=Field()
    out=reps(B,r,verbose)
    for j,(p,_) in enumerate(out):
        if j%101==0 or j==len(out)-1:
            check_direct(B,p,r)
    return dict(sign=r,orbits=sorted([a,b] for a,b in Counter(n for p,n in out).items()),
                mass=sum(n for p,n in out),rows=[[list(p),m] for p,m in out])


def tamper(c):
    raw=json.dumps(c)
    for k in ("duplicate","decimal","nan","bool","sign","mass","entry","omit","weight"):
        q=json.loads(raw)
        if k=="duplicate":bad='{"rows":[],'+raw[1:]
        elif k in ("decimal","nan","bool"):
            bad=raw.replace('"mass": 590500','"mass": '+{"decimal":"590500.0","nan":"NaN","bool":"true"}[k],1)
        else:
            if k=="sign":q["sign"]*=-1
            if k=="mass":q["mass"]-=1
            if k=="entry":q["rows"][0][0][1]^=1
            if k=="omit":q["rows"].pop()
            if k=="weight":q["rows"][-1][1]+=1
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
    cli.add_argument("--negative",action="store_true")
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    cli.add_argument("--verbose",action="store_true")
    args=cli.parse_args()
    dest=ROOT/("shear_diag_negative.json" if args.negative else "shear_diag.json")
    result=compute(-1 if args.negative else 1,args.verbose)
    if args.generate:
        dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
    verify(dest.read_text(),result)
    print("sign",result["sign"],"representatives",len(result["rows"]),"mass",result["mass"],result["orbits"])
    if args.tamper:
        tamper(result)
    print("VERIFIED twisted shear diagonal orbit cover")
