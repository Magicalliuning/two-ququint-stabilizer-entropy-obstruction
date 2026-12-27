#!/usr/bin/env python3
"""Certified minimum of P over all rays fixed by a Clifford of order 13.
Requires python-flint with Arb and Acb. Uses rigorous balls and integer comparison.
"""
from flint import arb,acb,acb_mat,ctx
from order13 import G,idx,dot,neg,plus,minus,is13
from itertools import product
from math import comb
from fractions import Fraction
import sys,json
ctx.dps=118
ctx.threads=1
S=0,1,3
assert is13(S)
def dagger(A):return A.conjugate().transpose()
def root(n):return acb(0,arb.pi()*2/n).exp()
def ball(x):
    if isinstance(x,Fraction):return arb(x.numerator)/x.denominator
    return arb(x)
def power(a,d):return a**d if d else arb(1)
def rows(k):
    w=root(5);t=root(13); a,b,c=S
    U=acb_mat([[(w**((dot(x,y)-3*(a*y[0]**2+2*b*y[0]*y[1]+c*y[1]**2))%5))/5 for x in G] for y in G])
    T=U*(-t**((-k)%13)/U.trace())
    I=acb_mat([[int(i==j) for i in range(25)] for j in range(25)])
    A=I
    for _ in range(12):A=A*T+I
    A=A*acb(1)/13
    assert (A*T-A).contains(acb_mat(25,25))
    def vec(sign):
        for j in range(25):
            v=[A[i,j]+sign*A[neg[i],j] for i in range(25)]
            n=sum(abs(x)**2 for x in v)
            if n>arb(1)/10**6:
                m=n.sqrt()
                return [x/m for x in v]
        raise ValueError('absent parity subspace')
    even=vec(1)
    if not k:return even,None
    odd=vec(-1)
    return odd,even
def H4(k):
    a,b=rows(k)
    def B(v,w):
        return acb_mat([[v[i]*w[j] for i,j in zip(plus[u],minus[u])] for u in range(25)])
    B0=B(a,a)
    if k==0:
        C=B0*dagger(B0)
        return (C*C).trace().real
    Bs=[B0,B(a,b)+B(b,a),B(b,b)]
    C=[[dagger(X)*Y for Y in Bs] for X in Bs]
    H=[[acb(0) for j in range(5)] for i in range(5)]
    for i,j,l,m in product(range(3),repeat=4):
        H[i+l][j+m]+=(C[i][j]*C[l][m]).trace()
    for i,j in product(range(5),repeat=2):
        assert (H[i][j]-H[j][i].conjugate()).contains(0)
    return H
def coeffs(k):
    H=H4(k)
    if k==0:return H
    d=[H[i][i].real for i in range(5)]
    a=abs(H[1][3])
    assert a>0
    J=H[0][4]*(H[1][3].conjugate()/a)**2
    b=J.real
    assert b>0
    E=2*abs(J.imag)+2*sum(abs(H[i][j]) for i in range(5) for j in range(i+1,5) if (i,j) not in [(0,4),(1,3)])
    assert E<arb(1)/10**84
    d[2]-=2*b+a**2/(4*b)
    # sum d_i x^i (1-x)^(4-i) gives the completed square lower envelope
    return d,E,a,b
def split(v):
    x=[v[0]];y=[v[-1]]
    while len(v)>1:
        v=[(a+b)/2 for a,b in zip(v,v[1:])]
        x.append(v[0]);y.append(v[-1])
    return x,y[::-1]
def positive(v,depth=0):
    if all(a>0 for a in v):return 1,depth
    assert depth<160 and v[0]>0 and v[-1]>0,('lower bound not established',depth)
    v1,v2=split(v)
    p,q=positive(v1,depth+1);r,s=positive(v2,depth+1)
    return p+r,max(q,s)
def evalp(d,x):return sum(v*power(x,i)*power(1-x,4-i) for i,v in enumerate(d))
def derivative(d,x):
    return sum((d[i+1]*(i+1)-(4-i)*d[i])*power(x,i)*power(1-x,3-i) for i in range(4))
def get_witness(D):
    d,E,a,b=D[2]; lo=Fraction(1,10);hi=Fraction(2,5)
    assert derivative(d,ball(lo))<0 and derivative(d,ball(hi))>0
    for _ in range(116):
        m=(lo+hi)/2
        if derivative(d,ball(m))>0:hi=m
        else:lo=m
    return lo
def checkupper(D,lower,upper,k,t):
    assert k in range(1,13) and 0<t<1
    d,E,a,b=D[k];x=ball(t)
    assert a<4*b
    V=evalp(d,x)
    assert V+E<ball(upper) and V-E>ball(lower),str(V)
def checklower(D,lower,emit=False):
    assert D[0]>ball(lower)
    counts=[]
    for k in range(1,13):
        d,E,a,b=D[k]
        v=[c/comb(4,i)-ball(lower)-E for i,c in enumerate(d)]
        p,q=positive(v);counts.append([p,q])
        if emit:print('k=%2d positive Bernstein pieces=%3d depth=%3d'%(k,p,q))
    return counts
def run():
    D=[coeffs(k) for k in range(13)]
    den=10**55
    if '--verify' in sys.argv:
        with open('purity13_certificate.json') as f:cert=json.load(f)
    else:
        t=get_witness(D)
        u=int((evalp(D[2][0],ball(t))*den).floor().unique_fmpz())
        cert=dict(k=2,t=str(t),den=den,num=u)
        cert['counts']=checklower(D,Fraction(u,den))
        with open('purity13_certificate.json','w') as f:json.dump(cert,f,indent=2)
    assert cert['den']==den
    lower=Fraction(cert['num'],den);upper=lower+Fraction(1,den)
    t=Fraction(cert['t'])
    assert lower>Fraction(17,200)
    checkupper(D,lower,upper,cert['k'],t)
    assert checklower(D,lower,True)==cert['counts']
    print('k=0 purity',D[0].str(60))
    print('strict lower 0.'+str(cert['num']).zfill(55))
    print('strict upper 0.'+str(cert['num']+1).zfill(55))
    for name,fn,args in [
        ('lower raised',checklower,(D,upper)),
        ('upper lowered',checkupper,(D,lower,lower,cert['k'],t)),
        ('wrong sector',checkupper,(D,lower,upper,1,t)),
        ('wrong witness',checkupper,(D,lower,upper,cert['k'],Fraction(1,2)))]:
        try:fn(*args)
        except AssertionError:print('REJECTED change',name)
        else:raise ArithmeticError(name)
    print('PASS')
if __name__=='__main__': run()
