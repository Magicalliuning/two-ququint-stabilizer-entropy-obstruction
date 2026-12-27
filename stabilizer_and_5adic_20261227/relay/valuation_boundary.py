#!/usr/bin/env python3
"""Integer identities for the four-active-row, one-constant-step case.

The only import from another checker is the small Laurent ring.
No algebraic-number or polynomial package is needed.
"""
from math import gcd
from pathlib import Path
import argparse
import json
from valuation_weights import LP, variable, check

ROOT=Path(__file__).resolve().parent
z,x,y,r=map(variable,range(4))
w=z.inv()
p3=z*z+z+1
p6=z*z-z+1
p12=z*z*z*z-z*z+1


def rem(f,p):
    # Ordinary division by a monic polynomial in z, coefficients in Z[x,y,r].
    h=LP(f)
    check(all(k[0]>=0 for k in h),"clear denominators before rem")
    n=max(k[0] for k in p)
    check(p[(n,0,0,0)]==1,"monic")
    while h:
        k=max(h)
        if k[0]<n:
            break
        a=(k[0]-n,)+k[1:]
        h=h-LP({a:h[k]})*p
    return h


def dense(f,n):
    check(all(k[1:]==(0,0,0) and 0<=k[0]<n for k in f),"expected short polynomial")
    return [f.get((i,0,0,0),0) for i in range(n)]


def corr(h,d):
    # Fourier transforms of d_scalar*q_i, with z=d_scalar^2.
    e=h-1
    t=[LP(0),LP(1),x,z*(e-y),z]
    u=[LP(0),LP(1),y,z*(e-x),z]
    return sum((u[i]*t[(i+d)%5] for i in range(5)),LP())-z*(h+int(d==0))


def compute():
    L=(1-z*z)*x-z*z-z*y-z*y*y
    K=1+2*z*z-z+z*z*(x+y)+(1+z*z)*x*y
    A=(1-z*z+4*z)*r+4*z*z-5*z-z*r*r
    B=1+17*z*z-6*z-8*z*z*r+(1+z*z)*r*r
    check(corr(0,1)==L and corr(0,0)==K,"nonzero frequencies")
    check(corr(5,1).subvar(1,r).subvar(2,r)==A,"zero frequency A")
    check(corr(5,0).subvar(1,r).subvar(2,r)==B,"zero frequency B")
    check(not any(corr(h,d) for h in (0,5) for d in (2,3)),"step two")
    # Symmetric pair X=Y.
    D=K.subvar(2,x)+(1+z*z)*w*L.subvar(2,x)
    check(D==(1-z)*p6*((z+1)*w*x+1),"symmetric factorization")
    q=1+z
    H=-(1-z*z)*z*q-z*z*q*q+z*z*q-z*z*z
    check(H==-z*p3,"symmetric substitution")
    # Nonsymmetric pair.
    S=z-1-w
    T=S*(S+1)+z
    check(L-corr(0,4)==z*(x-y)*(x+y-S),"pair subtraction")
    check(L==z*(x*y-(x+y)*(x+y+1)-z)+z*x*(x+y-S),"product")
    check(z*z*(1+2*z*z-z+z*z*S+(1+z*z)*T)==p3*p12,"nonsymmetric factors")
    Q=B+(1+z*z)*w*A
    check(Q.subvar(0,LP(1))==LP(10),"z=1")
    check(not rem(z*(Q-5*(2-z)*(r-2)),p6),"sixth linear")
    check(rem(A.subvar(3,LP(2)),p6)==z,"sixth terminal")
    check(p6.subvar(0,LP(2))==LP(3),"sixth exception")
    # In characteristic 3, z=-1. A=r^2-r, every pair has X=Y,
    # X^2+X-1=0. Equal roots give r=-X, distinct ones r=2.
    check(p3.subvar(0,LP(-1))==LP(1) and p12.subvar(0,LP(-1))==LP(1),"char3 pairs")
    check(L.subvar(2,x).subvar(0,LP(-1))==x*x+x-1,"char3 root")
    check(all(a%3==0 for a in (A.subvar(0,LP(-1))-r*r+r).values()),"char3 zero")
    check(all((u*u+u-1)%3 for u in (0,-1)) and (2*2-2)%3,"char3 terminal")
    # Phi_3 incl. mixed pair types. z=1 and Phi_6 handled first.
    check(not rem(z*(S-2*z),p3) and not rem((z+1)*z*z+z,p3),"third sums")
    check(not rem(-2*z-2*z*z-2,p3),"third mixed")
    third=[]
    for R,a,b in ((-4*z,3,-23),(-4*z*z,15,25),(LP(2),-3,-11)):
        l=rem(A.subvar(3,R),p3)
        m=rem(B.subvar(3,R),p3)
        check(l==a*z and m==b*z and gcd(a,b) in (1,5),"third end")
        third.append([dense(rem(R,p3),2),a,b,gcd(a,b)])
    # Phi_12 with both pairs nonsymmetric.
    R=2-2*z*z*z
    check(not rem(z*(-2*S-R),p12),"twelfth sum")
    l=rem(A.subvar(3,R),p12)
    m=rem(B.subvar(3,R),p12)
    check(l==2+z+2*z*z and m==1-14*z+z*z,"twelfth end")
    check(l-2*m==29*z and p12==(z*z+1)*(z*z+1)-3*z*z,"twelfth factors")
    check(gcd(29,14*14-3)==1,"twelfth char")
    # m=2: allowed coordinates force no adjacent 0-displacement pair.
    I=set(range(5))
    edge={1,4}
    row2=I-edge
    row3={u for u in I if all((u-v)%5 not in edge for v in edge)}
    check(row2=={0,2,3} and row3==edge,"two-line restrictions")
    check(not(edge&row2 or row2&row3 or row3&{0}),"zero lag missing")
    return dict(width2=[sorted(edge),sorted(row2),sorted(row3),[0]],
                pair_polynomials=[dense(p3,3),dense(p6,3),dense(p12,5)],
                z1=10,phi6_exception=3,phi3=third,
                phi12=[dense(l,4),dense(m,4),29,193])


def verify(cert,result):
    check(json.dumps(cert,sort_keys=True)==json.dumps(result,sort_keys=True),"certificate mismatch")


def tamper(cert,result):
    for name in result:
        bad=json.loads(json.dumps(cert))
        if isinstance(bad[name],list):
            bad[name].pop()
        else:
            bad[name]+=1
        try:
            verify(bad,result)
        except ValueError as reason:
            print("REJECT",name,reason)
        else:
            raise RuntimeError(name)
    check(not rem(p12,p12) and rem(p12+1,p12)==LP(1),"polynomial control")
    print("CONTROL monic remainders 0 and 1")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    file=ROOT/"valuation_boundary.json"
    result=compute()
    if args.generate:
        file.write_text(json.dumps(result,indent=2)+"\n")
    cert=json.loads(file.read_text())
    verify(cert,result)
    for k,v in cert.items():
        print(k,v)
    if args.tamper:
        tamper(cert,result)
    print("VERIFIED constant-step boundary, characteristic 3 included")
