"""Characteristic-five polynomial checks for WINDOW.md.
No evaluation at random parameters. Projected coefficients live in polynomial
rings, including the fifth powers of the two linear coefficients.
"""
import sys
from collections import Counter
from itertools import product
from math import factorial
import check_adic5 as r
from check_adic5 import require
def exp(X):
    return sum((X**i*pow(factorial(i),-1,5) for i in range(5)),r.poly(0))
def kernel(fault=0):
    x,y=r.ring(2)
    def gamma(A,B):
        return x*y*(B.diff(0)-A.diff(1))-y*B+x*A
    K={1:[(y,0*x),(0*x,x)],2:[(x*y,x*0),(x*0,x*y)],3:[(x*x*y,0*x),(x*y*y,x*x*y),(0*x,x*y*y)]}
    if fault:K[3][1]=(x*y*y,-x*x*y)
    for m in (1,2,3):
        cols=[x**i*y**(m-i) for i in range(m+1)]
        output=[gamma(a,0*x) for a in cols]+[gamma(0*x,b) for b in cols]
        require(all(len(u)<=1 for u in output),'monomial columns')
        rank=len({j for h in output for j in h})
        require(all(not gamma(*v) for v in K[m]),'closed numerator kernel')
        pivots=[next((j,k) for j,v in enumerate(u) for k in v) for u in K[m]]
        require(rank+len(set(pivots))==len(output),'complete kernel')
        print('Gamma degree',m,'rank',rank,'nullity',len(K[m]))
    for m in (5,7):
        vals=[x**i*y**(m-i) for i in range(m-4,5)]
        out=[{(j,k) for j in (0,1) for k in x*y*f.diff(j)} for f in vals]
        require(all(s and all(not s&t for t in out if s is not t) for s in out),'injectivity')
    print('XY times gradient injective in degrees 5 and 7')
def cartier(fault=0):
    x,a,b,c,d=r.ring(1,4)
    w=1+a*x+b*x**2+c*x**3+d*x**4
    require((w.diff(0)*w**4).coeff(4)==a**5+fault,'Cartier coefficient')
    print('formal univariate logarithmic coefficient PASS')
def logarithms(fault=0):
    x,y,u,v=r.ring(2,2)
    p=1+u*x+v*y+x*y
    q=p**4
    t=p.diff(0)*q-u;s=p.diff(1)*q-v
    require((t*s*p).coeff(4,4)==u*v-1+fault,'mixed log moment')
    require(t+u-u*(1+u*x)**4==(1-u*v)*y*q*(1+u*x)**4,'split logarithm')
    a,T,U,L=r.ring(2,2)
    F=1+U*a
    n=L*(U*F**4-U)
    require((F*exp(T*n)).coeff(4,2)==3*L**2*U**6,'polar terminal')
    H=(1+U*(a+3*T))**3*(1+U*(a-3*T))**3
    require(H.coeff(4,2)==(-3*4)*U**6,'regular terminal')
    print('formal mixed moment and separated terminal residues PASS')
def terminal(fault=0):
    x,y,a,b,c,d,l,m=r.ring(2,6)
    p=1+x*y
    g=a*x**3+b*x**2*y+c*x*y**2+d*y**3
    A=p**3*exp(l*x)*exp(m*y)*exp(g)
    B=p**3*exp(-l*x)*exp(-m*y)*exp(-g)
    require(A*B==p,'norm')
    for j,k,w in [(0,l,x),(1,m,y)]:
        h=3*(A.diff(j)*B-A*B.diff(j))
        require(h==p*(k+k**5*w**4+g.diff(j)),'odd logarithmic shift')
    h=(A.diff(0).diff(1)*B-A.diff(0)*B.diff(1)-
       A.diff(1)*B.diff(0)+A*B.diff(0).diff(1))*4
    require(h.coeff(4,4)==4*(1-l**5*m**5)+fault,'even mixed coefficient')
    print('even case, symbolic 6-parameter identity PASS')
def residual_example(fault=0):
    # A nonzero example in the bare four-factor equation (before physical labels).
    x,y,u,v,p,q=r.ring(6)
    def A(a,b):
        return 1+a+b+3*a**2+4*a*b+3*b**2+3*sum((a**i*b**(4-i) for i in range(5)),r.poly(0))+fault*a**2
    h=A(x+u,y+v)*A(x-u,y-v)
    k=A(-x+p,-y+q)*A(-x-p,-y-q)
    require(not (h*k).coeff(4,4),'unlifted example')
    require(A(x,y)*A(-x,-y)==1+x*y,'example norm')
    print('bare four-factor example PASS; extra weighted conditions required')
def jet(fault=0):
    # Four formal spatial variables, three unrestricted quadratic coefficients.
    # Coefficients in h through 10 in F5[x,y,u,v,a,b,c] / (x^5,y^5,u^5,v^5)^2.
    # Higher h-powers are already zero by total degree.
    x,y,u,v,a,b,c=r.ring(0,7)
    def g(x,y):return a*x*x+b*x*y+c*y*y
    F=[g(x+3*u,y+3*v),-g(x-3*u,y-3*v),
       -x*(2*a*u+b*v),-y*(b*u+2*c*v)+fault*a*y*v]
    def trunc(t):return r.Poly({k:m for k,m in t.items() if sum(v//5 for v in k[:4])<2})
    def multiply(t,s):
        d={}
        for k,w in t.items():
            for j,v in s.items():
                ix=k[0]+j[0],k[1]+j[1],k[2]+j[2],k[3]+j[3]
                if ix[0]//5+ix[1]//5+ix[2]//5+ix[3]//5>=2:continue
                h=ix+(k[4]+j[4],k[5]+j[5],k[6]+j[6])
                d[h]=d.get(h,0)+w*v
        return r.Poly(r.clean(d))
    terms={0:r.one}
    for f in F:
        next_terms={}
        h=r.one
        for j in range(5):
            if j:h=multiply(h,f)*pow(j,-1,5)
            for i,v in terms.items():
                if i+j<=10:next_terms[i+j]=next_terms.get(i+j,r.poly(0))+multiply(v,h)
        terms=next_terms
    require(all(not t for k,t in terms.items() if k not in (0,5)),'quadratic exponential high-order cancellation')
    require(terms[5] and all(sum(v//5 for v in k[:4])==1 for k in terms[5]),'quintic error in I')
    print('quadratic shear mod I^2 formal coefficients PASS, h^5 terms',len(terms[5]))
if __name__=='__main__':
    for test in [kernel,cartier,logarithms,terminal,residual_example,jet]:
        test()
        if '--tamper' in sys.argv:
            try:test(1)
            except ValueError as e:print('REJECT',e)
            else:raise RuntimeError('tamper accepted for '+test.__name__)
    print('WINDOW finite algebra PASS')

