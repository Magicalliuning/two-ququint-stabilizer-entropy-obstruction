"""Finite algebra checks for ADIC5.md. Python standard library, F_5.
Builds the polynomials themselves, not just their values at rational points.
Each use of the polynomial ring explicitly sets the number of truncated axes.
"""
from itertools import product
from math import factorial
import sys

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def clean(d):
    return {k:v%5 for k,v in d.items() if v%5}

def ring(truncated, free=0):
    global ntr, z, one
    ntr = truncated
    z = (0,)*(truncated+free)
    one = Poly({z:1})
    return [Poly({z[:i]+(1,)+z[i+1:]:1}) for i in range(len(z))]

def poly(p):
    return p if isinstance(p,Poly) else Poly({z:p%5} if p%5 else {})

class Poly(dict):
    def __neg__(self):
        return Poly({k:-v%5 for k,v in self.items()})
    def __add__(self, other):
        d=self.copy()
        for k,v in poly(other).items():
            d[k]=d.get(k,0)+v
        return Poly(clean(d))
    __radd__=__add__
    def __sub__(self, other):
        return self + (-other)
    def __rsub__(self,other):
        return other + (-self)
    def __mul__(self, other):
        if isinstance(other,int):
            return Poly(clean({k:v*other for k,v in self.items()}))
        d={}
        for a,x in self.items():
            for b,y in other.items():
                k=tuple(i+j for i,j in zip(a,b))
                if any(i>=5 for i in k[:ntr]):
                    continue
                d[k]=d.get(k,0)+x*y
        return Poly(clean(d))
    __rmul__=__mul__
    def __pow__(self,j):
        p=one
        for _ in range(j):
            p=p*self
        return p
    def diff(self,i):
        return Poly(clean({k[:i]+(k[i]-1,)+k[i+1:]:v*k[i]
                           for k,v in self.items() if k[i]}))
    def coeff(self,*idx):
        """Extract first len(idx) exponents and retain remaining formal variables."""
        m=len(idx)
        return Poly({z[:m]+k[m:]:v for k,v in self.items() if k[:m]==idx})
    def at(self,*idx):
        return self.get(idx+z[len(idx):],0)
    def ones(self):
        return sum((v for v in self.values()),0)%5

def exceptional(tamper=False):
    X,Y,u,v=ring(2,2)
    P=1+u*X+v*Y+X*Y
    H=X**4*Y**4
    for r in (7,6,5,4):
        hx,hy=(P*H.diff(i) for i in (0,1))
        for a in range(r-4,5):
            b=r-a
            if a and b<4:
                val=hx.coeff(a,b+1)*pow(a,-1,5)
            else:
                require(b and a<4,'injection')
                val=hy.coeff(a+1,b)*pow(b,-1,5)
            H=H-val*X**a*Y**b
    if tamper:
        H=H+X**4
    M,N=(P*H.diff(i) for i in (0,1))
    require(all(i+j<=4 for h in (M,N) for i,j,_,_ in h),'exceptional recursion')
    require((M*H.diff(1)).coeff(4,4)==-((u*v-1)**4),'off-diagonal identity')
    require(not (M*H.diff(0)).coeff(4,4) and
            not (N*H.diff(1)).coeff(4,4),'diagonal identities')
    def evaluate(h):
        return sum((X**a*Y**b*w for (a,b,_,_),w in h.items()),poly(0))
    E=(X-Y)**4*(1+X)**4
    require(evaluate(H)==E,'exceptional form')
    require(evaluate(M)==-((1+X)*(X-Y)**3) and
            evaluate(N)==(1+Y)*(X-Y)**3,'exceptional gradient')
    require(not E**2 and not E*E.diff(0) and not E*E.diff(1),'square and derivative')
    require(E*((1+X)*(1+Y))**3==(X-Y)**4,'pole residue')
    print('formal u,v: exceptional recursion and pairings PASS; terms',len(H),len(M),len(N))

def flat_rows(tamper=False):
    X,Y,a,b,c,d=ring(2,4)
    P=(1+X)*(1+Y)
    E=(X-Y)**4*(1+X)**4
    g=E+a*Y**3+b*X*Y**2+c*X**2*Y+d*X**3
    dx,dy=g.diff(0),g.diff(1)
    # Only s-total and T-total up to four can be used.
    Q={}
    for r in range(5):
        for s in range(5-r):
            B=P*dx**r*dy**s
            for i in range(5):
                for j in range(5-i):
                    den=factorial(i)*factorial(j)*factorial(r)*factorial(s)
                    h=B.coeff(4-i,4-j)*pow(den,-1,5)
                    if h:
                        Q[i,j,r,s]=h
    R=[]
    for i,j in product(range(5),repeat=2):
        q=poly(0)
        want=(i,4-i,j,4-j)
        for k,f in Q.items():
            l=tuple(x-y for x,y in zip(want,k))
            if l in Q:
                q=q+f*Q[l]*((-1)**sum(l))
        require(q and all(sum(k)<=4 and not k[0] and not k[1] for k in q),'quartic row')
        R.append(q)
    if tamper:
        R[0]=R[0]+1
    require(R[0]==(b*c+b+c)**2,'first row square')
    return R,(a*d+a+d,b*c+b+c),(a,b,c,d)

def mac_check(R,roots,vars, tamper=False):
    # Ordinary ring k[a,b,c,d], including fifth and sixth powers.
    cols=sorted([h for h in product(range(7),repeat=4) if sum(h)<=6],
                key=lambda h:(sum(h),h),reverse=True)
    num={k:j for j,k in enumerate(cols)}
    require(len(cols)==210,'column count')
    def vector(f,m=(0,0,0,0)):
        return {num[tuple(a+b for a,b in zip(k[2:],m))]:w for k,w in f.items()}
    basis={}
    rows=0
    def reduce(r):
        while r:
            i=min(r)
            if i not in basis:
                break
            x=r[i]
            for j,y in basis[i].items():
                v=(r.get(j,0)-x*y)%5
                if v:
                    r[j]=v
                elif j in r:
                    del r[j]
        return r
    def insert(polys,degree):
        nonlocal rows
        for f in polys:
            for m in cols:
                if sum(m)>degree:
                    continue
                rows+=1
                r=reduce(vector(f,m))
                if r:
                    j=min(r)
                    a=pow(r[j],-1,5)
                    basis[j]={h:t*a%5 for h,t in r.items()}
    insert(R,2)
    require((rows,len(basis))==(375,175),'first rank')
    for f in roots:
        require(not reduce(vector(f**2+int(tamper))),'square in first span')
    print('ordinary polynomial ring: 375 x 210, rank 175; both squares PASS')
    insert(roots,4)
    require((rows,len(basis))==(515,194),'second rank')
    for f in vars:
        require(not reduce(vector(f**5)),'fifth power in second span')
        require(reduce(vector(f**5+1)),'inconsistent inhomogeneous test')
    print('ordinary polynomial ring: 515 x 210, rank 194; all four fifth powers PASS')

def terminal(tamper=False):
    X,Y,U,V,J,K,h=ring(6,1)
    def pair(F,G):
        return ((F(X+U,Y+V)*F(X-U,Y-V))*
                (G(X+J,Y+K)*G(X-J,Y-K))).coeff(4,4)
    def top(x,y):
        return x**3*y**3
    require(pair(top,top).at(0,0,4,4,4,4)==1,'regular terminal')
    def pole(x,y):
        return ((1+x+y)*(1+y))**3 + h*x**4
    def conjugate(x,y):
        return ((1+x+y)*(1+y))**3 + (1 if tamper else -1)*h*x**4
    test=pair(pole,conjugate).coeff(0,0,4,0,4,4)
    require(test==3*h**2,'exceptional terminal')
    print('regular and exceptional terminal coefficients PASS: 1, 3*gamma^2')

def cubic(tamper=False):
    # Direct expansion of the four shifted cubes, no determinant shortcut.
    X,Y,d,f,V,W,u,v,a=ring(6,3)
    def shifted(r):
        z=X+r*d
        def factor(t):
            y=Y+r*f+t*3*W
            return (1+u*z+v*y+z*y)**3
        H=factor(1)*factor(-1)
        return H*sum(((3*r*a*z**2*V)**i*pow(factorial(i),-1,5)
                      for i in range(5)),poly(0))
    H1=shifted(1)
    H2=shifted(-1)
    # Extract just two target coefficients, with parameters formal.
    def at(k):
        t=poly(0)
        keys={x[:6] for x in H1}
        q={x[:6] for x in H2}
        for r in keys:
            s=tuple(a-b for a,b in zip(k,r))
            if s in q:
                t=t+H1.coeff(*r)*H2.coeff(*s)
        return t
    r=at((4,4,4,0,0,4))
    require(r==-((u*v-1)**4),'cubic determinant')
    w=at((4,4,2,4,2,4))
    require(w==(-72+int(tamper))*a**2*v**10,'cubic last coefficient')
    print('formal u,v,a: direct cubic terminal PASS: -(uv-1)^4, -72*a^2*v^10')

def bad(test):
    try:
        test()
    except ValueError as e:
        print('REJECT',e)
        return
    raise RuntimeError('tamper accepted')

if __name__=='__main__':
    exceptional()
    rows=flat_rows()
    mac_check(*rows)
    if '--tamper' in sys.argv:
        bad(lambda:mac_check(*rows,tamper=True))
        bad(lambda:flat_rows(True))
        bad(lambda:exceptional(True))
    terminal()
    cubic()
    if '--tamper' in sys.argv:
        bad(lambda:terminal(True))
        bad(lambda:cubic(True))
    print('ADIC5 finite algebra PASS')
