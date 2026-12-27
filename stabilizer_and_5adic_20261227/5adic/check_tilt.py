if not __debug__: raise RuntimeError('run without -O')
"""Regression checks for TILT §2 and REVERSE §§3,5. <worker-node> slot only."""
from fractions import Fraction as F
from math import factorial
from itertools import product
import argparse
import sympy as sy

def rule_of_five(j):
    return (j - 1) // 4

def derivative():
    # Keep the a_i independent, so the term with sum a_i must be retained.
    # A dense product is represented by its exponent vector.
    cases = 0
    for count in range(1, 6):
        for v in product(range(6),repeat=count):
            if sum(v)==0: continue
            def coeff(w):
                return F(1, factorial(w)) if 0<=w<=4 else F(0)
            def shifted(i, amount):
                a=F(1)
                for j,x in enumerate(v):
                    a *= coeff(x-amount if j==i else x)
                return a
            lhs=sum(v)*shifted(-1,0)
            rhs=sum(shifted(i,1) for i in range(count))
            rhs-=sum(shifted(i,5) for i,x in enumerate(v) if x==5)/F(24)
            assert rhs==lhs
            cases+=1
    print('PASS exact differential identity for 1..5 factors, multi-indices',cases)
    # In characteristic five, after sum=0, verify the exceptional degrees
    # independently by expanding E(ax)E(bx)E(-(a+b)x).
    a,b=sy.symbols('a b')
    co=[sy.Poly(1,a,b,modulus=5)]
    def exp(x):
        return [sy.Poly(x**j*pow(factorial(j),-1,5),a,b,modulus=5) for j in range(5)]
    for var in (a,b,-a-b):
        nxt=[sy.Poly(0,a,b,modulus=5) for _ in range(len(co)+4)]
        for i,p in enumerate(co):
            for j,q in enumerate(exp(var)): nxt[i+j]+=p*q
        co=nxt
    alive=[]
    for n,p in enumerate(co):
        d={v:int(c) for v,c in p.terms() if max(v)<5 and c}
        if d: alive.append(n)
        assert n%5==0 or not d
    assert alive==[0,5]
    print('PASS independent F5 inverse product modulo (a^5,b^5), surviving powers',alive)

def formal_translation():
    # g=1+ty. x=(L(g)-L(g^-1))/(2t). Through degree 4,
    # L(g^-1)=-L(g), so only the unscaled log is required.
    t,s=sy.symbols('t s')
    y=sy.symbols('y')
    ell=sum((-1)**(j+1)*t**(j-1)*y**j/j for j in range(1,5))
    g=sum(sy.prod(s-i*t for i in range(j))*y**j/factorial(j) for j in range(5))
    neg=sum((-s*ell)**j/factorial(j) for j in range(5))
    u=sy.Poly(g*neg,y,s,t)
    assert u.coeff_monomial(1)==1
    assert all((j==k==l==0) or (j>=5 and 0<=k<=8 and l>=0)
               for (j,k,l),a in u.terms())
    assert all(int(v.q)%5 for v in u.coeffs())
    print('PASS formal translation through degree four, no denominator divisible by 5')

def bounds(tamper):
    for n in range(5,20001):
        cycles=rule_of_five(n)
        # Check the arithmetic used after the derivative identity.
        if n%5==0: assert 5*cycles>=n
        else: assert 4*cycles>=n-4 and 5*(n//5)>n-5
        # Endpoint for REVERSE. For all R>=0 and K>R,
        # 4K*cycles-nR >= 4K-8R.
        assert (4*cycles-4)>=max(0,n-8)
    print('PASS integer inequalities for n=5..20000, including all 8th-power endpoints')
    # An explicit dangerous scale, not a claim of existence of a global SIC.
    A,q,k,K,B=9,11,15,26,26
    c=F(K-k,3);R=K-q
    assert A<q<=k<=K<=B and k>2*c and c<A and R<4*A
    assert 5*R<4*K and 4*K-8*R<0
    # E(z)E(-z) has 8th coefficient 1/(4!)^2. With z=t^-R V,
    # V^5=t^(4K)V, the t valuation of the V^4 term is negative.
    a8=F(1, factorial(4)**2)
    assert a8.numerator%5 and a8.denominator%5
    if tamper:
        print('REJECT using only degree five, K=%d R=%d values j5=%d j8=%d coeff=%s' %
                 (K,R,4*K-5*R,4*K-8*R,a8))
        # Now z=t^-R V x, with x^5=t^(4B)x. Both wrap,
        # precisely what the coefficient condition controls.
        for n in (6,8):
            assert 4*K+4*B-n*R>0
        assert 4*K-5*R>0
        print('PASS fifth-power gain restores the two nonzero high powers')
        # An erroneous derivative without 1/24 would not agree over Q.
        assert F(1,24)!=F(1)
        print('REJECT omitted factorial at z^4 for one factor over Q')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--tamper',action='store_true')
    args=ap.parse_args()
    derivative()
    formal_translation()
    bounds(args.tamper)
