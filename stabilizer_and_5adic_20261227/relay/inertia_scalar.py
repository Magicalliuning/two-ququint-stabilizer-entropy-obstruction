#!/usr/bin/env python3
"""No fixed vector on the active C3 plane pair. Semisimple order 24
or order 24 times commuting unipotent order five. The twisted direction
is evaluated over F(3^40)=F(3^8)[r], r^5=w, retaining every r power.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import json
import argparse
import sys
from inertia_ternary import D,PAIRS,prod,plus,exp,cube,W,ADD,MUL,I,K,check,field_checks,verify

ROOT=Path(__file__).resolve().parent
ORIGIN=(0,0)
UNIT=(1,0)
G=tuple(product(I,repeat=2))
N=6560


def add5(x,y):
    return (x[0]+y[0])%5,(x[1]+y[1])%5


def norm(x):
    return (x[0]**2-2*x[1]**2)%5


def mul5(x,y):
    a,b=x
    c,d=y
    return (a*c+2*b*d)%5,(a*d+b*c)%5


def roots():
    out=[]
    for x in G:
        a=UNIT
        vals=[]
        for i in range(24):
            vals.append(a)
            a=mul5(a,x)
        if len(set(vals))==24 and a==UNIT:
            check(set(vals)==set(G)-{ORIGIN},"primitive")
            check(vals[5]==(x[0],-x[1]%5),"conjugate")
            if x<vals[5]:out.append((x,vals))
    check(len(out)==4,"primitive pairs")
    return out


class Field:
    def __init__(self):
        field_checks()
        self.g=next(a for a in D if a and all(exp(a,N//p)!=1 for p in (2,5,41)))
        value=1
        self.antilog=[]
        for i in range(N):
            self.antilog.append(value)
            value=prod(value,self.g)
        self.log={x:i for i,x in enumerate(self.antilog)}
        check(len(self.log)==N and value==1 and 0 not in self.log,"generator")
        self.w=self.log[W[1]]
        check(set(self.antilog[i*self.w%N] for i in I)==set(W),"fifth roots")
        check(pow(3,8,25)==11 and pow(3,40,25)==1 and N%25==10,"radical Frobenius")
        check(all(exp(x,3)==cube(x) for x in D),"field multiplication")
        self.a=bytes(PAIRS[x][0] for x in self.antilog)
        self.b=bytes(PAIRS[x][1] for x in self.antilog)

    def element(self,n):
        return self.antilog[n%N]

    def zero(self,terms):
        # Each term is r^v * g^k. Compare in all five radical coordinates.
        residues=[0]*5
        for v,k in terms:
            t,j=divmod(v,5)
            residues[j]=plus(residues[j],self.element(k+t*self.w))
        return not any(residues)


def diagonal(B,idx):
    # Terrain off the origin consists of eight triples.
    out=[]
    pairs=[(idx.get(s),idx.get(add5(s,UNIT))) for s in G]
    for p in D:
        table={None:1}
        v=p
        for i in range(8):
            table[i]=v
            v=cube(v)
        total=0
        for u,w in pairs:total=plus(total,prod(table[u],table[w]))
        if total==2:out.append(p)
    check(len(out)==82 and 0 not in out,"82 diagonal choices")
    return sorted(out)


def coefficients(idx,eps,twist):
    # x_j=r^a * g^(u X+v P) for the log X of the seed, log P of its diagonal.
    # The other variable has the opposite radical exponent.
    x=[(twist,1,0)]
    y=[(-twist,-1,1)]
    for j in range(1,9):
        shift=5*twist*pow(3*eps,j,5)
        r,s=x[-1],y[-1]
        if eps==-1:r,s=s,r
        def step(z,h):
            return (3*z[0]+h)%25,3*z[1]%N,3*z[2]%N
        x.append(step(r,shift))
        y.append(step(s,-shift))
    check(x[8]==tuple(k%d for k,d in zip(x[0],(25,N,N))) and
          y[8]==tuple(k%d for k,d in zip(y[0],(25,N,N))),"closed seeds")
    for t in idx:
        check(x[idx[t]][0]%5==(twist*norm(t))%5 or not twist,"norm shape")
    return [{t:row[j] for t,j in idx.items()} | {ORIGIN:(0,0,0)} for row in (x,y)]


def combine(terms):
    return tuple(sum(row[i] for row in terms) for i in range(3))


def equations(B,X,Y):
    out=[]
    for t in G:
        if t==ORIGIN:continue
        row=[]
        for s in G:
            v=add5(s,UNIT)
            a,u,w=combine([X[s],Y[v],Y[add5(s,t)],X[add5(v,t)]])
            row.append((u%N,w%N,a))
        check(len({a%5 for u,w,a in row})==1,"common radical residual")
        out.append([t,[(u,w,(a//5)*B.w%N) for u,w,a in row]])
    out.sort(key=lambda r:(r[0]!=UNIT,r[0]))
    return out


def literal(B,X,Y,p,x,t):
    def vals(tab):
        return {s:(v,(u*x+w*p)%N) for s,(v,u,w) in tab.items()}
    a,b=vals(X),vals(Y)
    for s in G:
        i,j=a[s]
        k,l=b[s]
        check((i+k)%25==0,"paired radical")
    terms=[]
    for s in G:
        v=add5(s,UNIT)
        u=add5(s,t)
        w=add5(u,UNIT)
        z=[a[s],b[v],b[u],a[w]]
        terms.append(tuple(map(sum,zip(*z))))
    return B.zero(terms)


def fixed(B,q,p):
    return [(u,(w*p+c)%N) for u,w,c in q]


def filter_all(B,eq):
    # Multiply characters of the F(3^8) group and add using the two F81 limbs.
    # The zero check is on the actual values, never on sums of exponents.
    v,w=B.a,B.b
    out=[]
    for x in range(N):
        r=s=0
        for u,c in eq:
            k=(u*x+c)%N
            r=ADD[r][v[k]]
            s=ADD[s][w[k]]
        if r==s==0:out.append(x)
    return out


def representatives(pvals,twist):
    used=set()
    reps=[]
    for p in pvals:
        if p in used:continue
        r={exp(p,3**j) for j in range(0,8,4 if twist else 1)}
        check(not (r&used) and r<=set(pvals),"seed orbit")
        used.update(r)
        reps.append((p,len(r)))
    check(used==set(pvals),"all seeds")
    return reps


def compute(twist,verbose):
    B=Field()
    cases=[]
    for t,row in roots():
        idx={s:j%8 for j,s in enumerate(row)}
        check(all(norm(row[i])==pow(norm(t),i,5) for i in range(24)),"norm")
        pvals=diagonal(B,idx)
        for eps in (1,-1):
            if twist and norm(t)!=3*eps%5:continue
            X,Y=coefficients(idx,eps,twist)
            eq=equations(B,X,Y)
            steps=[list(z) for z,q in eq]
            obs=[]
            for i,(u,weight) in enumerate(representatives(pvals,twist)):
                p=B.log[u]
                pts=filter_all(B,fixed(B,eq[0][1],p))
                counts=[len(pts)]
                for x in (0,1,N-1,(i*137)%N,*pts):
                    check(literal(B,X,Y,p,x,eq[0][0])==(x in pts),"first literal")
                for a,q in eq[1:]:
                    coeff=fixed(B,q,p)
                    new=[]
                    for x in pts:
                        flag=B.zero((0,v*x+c) for v,c in coeff)
                        check(flag==literal(B,X,Y,p,x,a),"literal progression")
                        if flag:new.append(x)
                    pts=new
                    counts.append(len(pts))
                obs.append([u,weight,counts,pts])
            total=[len(obs)*N]+[sum(row[2][i] for row in obs) for i in range(24)]
            cases.append([list(t),eps,steps,pvals,obs,total])
            if verbose:print(list(t),eps,total[:5],total[-1],file=sys.stderr,flush=True)
    counts=[sum(r[-1][i] for r in cases) for i in range(25)]
    return dict(twist=twist,kappa=K,generator=B.g,rootlog=B.w,cases=cases,counts=counts)


def tamper(c):
    raw=json.dumps(c)
    for key in ("duplicate","decimal","nan","boolean","twist","seed","weight","profile","sign","root","hit","omit"):
        q=json.loads(raw)
        if key=="duplicate":bad='{"cases":[],'+raw[1:]
        elif key in ("decimal","nan","boolean"):bad='{"extra":'+{"decimal":"1.0","nan":"NaN","boolean":"true"}[key]+','+raw[1:]
        else:
            if key=="twist":q["twist"]^=1
            if key=="seed":q["cases"][0][3][1]+=1
            if key=="weight":q["cases"][1][4][0][1]+=1
            if key=="profile":q["cases"][1][4][0][2][0]+=1
            if key=="sign":q["cases"][1][1]*=-1
            if key=="root":q["rootlog"]+=1
            if key=="hit":q["cases"][0][4][0][3].append(1)
            if key=="omit":q["cases"].pop()
            bad=json.dumps(q)
        check(raw!=bad,"changed input")
        try:verify(bad,c)
        except ValueError:print("REJECT",key)
        else:raise RuntimeError(key)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    for flag in ("generate","twist","tamper","verbose"):cli.add_argument("--"+flag,action="store_true")
    args=cli.parse_args()
    out=compute(int(args.twist),args.verbose)
    dest=ROOT/("inertia_scalar_twist.json" if args.twist else "inertia_scalar.json")
    if args.generate:dest.write_text(json.dumps(out,separators=(",",":"))+"\n")
    verify(dest.read_text(),out)
    for row in out["cases"]:print("mode",row[:2],"profiles",len(row[-2]),"counts",row[-1])
    print("totals",out["counts"])
    if args.tamper:tamper(out)
    print("VERIFIED fixed-point-free ternary inertia",out["twist"])
