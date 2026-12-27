"""Finite checks for GATE.md. Only the Python standard library. No solution search."""
from itertools import product,combinations
from collections import Counter
import sys
if not __debug__:raise RuntimeError('requires Python assertions')
G=list(product(range(5),repeat=2))
R=[a for a in G if a<tuple(-x%5 for x in a)]
def signs(neg):
    t={a for i in neg for a in [R[i],tuple(-x%5 for x in R[i])]}
    return [1-2*(a in t) for a in G]
# The point polynomial 1-(L-x)^4 gives each column of the interpolation matrix.
def indicator(x):
    return [(1-x**4)%5,4*x**3%5,-6*x*x%5,4*x%5,-1]
def coefficient(f,a,b):
    return sum(t*indicator(x)[a]*indicator(y)[b] for (x,y),t in zip(G,f,strict=True))%5
def matrix(f):
    return [[coefficient([s*g[i]**5 for s,g in zip(f,G,strict=True)],a,7-a)
            for i in (0,1)] for a in (3,4)]
def det(M):
    return (M[0][0]*M[1][1]-M[1][0]*M[0][1])%5
def sign_check(tamper):
    for i in range(5):
        for j in range(5):
            assert sum(x*j**s for s,x in enumerate(indicator(i)))%5==int(i==j)
    cnt=Counter();bad=None
    for n in (5,10):
        for a in combinations(range(12),n):
            f=signs(a)
            assert not sum(f)%5
            q=lambda r,s:sum(t*x**r*y**s for (x,y),t in zip(G,f,strict=True))%5
            A,B,C=q(2,0),q(1,1),q(0,2)
            M=matrix(f)
            assert M==[[A,B],[B,C]],(a,M,A,B,C)
            assert coefficient(f,4,4)==0
            cnt[n,bool(det(M))]+=1
            if det(M):
                assert any(coefficient(f,j,6-j) for j in (2,3,4))
                if bad is None: bad=[M[0],M[0]]
    assert sum(cnt[n,True] for n in (5,10))==660
    print('PASS seventh-degree matrix equals second moments',sorted(cnt.items()))
    if tamper:
        assert not det(bad) and not det(matrix(signs([])))
        print('REJECT repeated seventh-degree row and constant sign table')
def pair_rules(tamper):
    # Encode coefficients as counters in odd/even parts, using the five actual m values.
    expected={
        1:[(0,1,2),(2,3,2)], 2:[(0,2,2),(1,1,1),(3,3,1)],
        3:[(0,3,2),(1,2,2)], 4:[(1,3,2),(2,2,1)]}
    for j in expected:
        a=Counter()
        for i,k in product(range(4),repeat=2):
            a[min(i,k),max(i,k)]+=sum(indicator(m)[j]*m**(i+k) for m in range(5))%5
        assert +a==Counter({(i,k):v for i,k,v in expected[j]})
    # In the odd-leading branch put D=1 and L any independent indeterminate.
    # B=b L^2/D; U=u L^3/D^2; H=b*u*f*L^5/D^3.
    b=(-pow(2,-1,5))%5;u=(-b)%5
    assert not (2*b+1)%5 and not (u+b)%5
    assert (b*b+2*u)%5==0
    assert (b*u)%5==1
    print('PASS exact four coefficient identities; B,U,seventh coefficient',b,u,b*u%5)
    if tamper:
        assert sum(indicator(m)[2]*m**6 for m in range(5))%5!=0
        assert (b*b-2*u)%5!=0
        print('REJECT omitting m^6 and changing the sign of 2UL')
def monomial_check(tamper):
    # Exact leading-order sign checks on the normalized rational fan,
    # also checked for all positive integral p,r<=200. The proof uses inequalities in GATE.md.
    from fractions import Fraction as F
    classes=Counter()
    for p,r in product(range(1,201),repeat=2):
        s=F(p+r,2)
        if r>=3*p:
            assert s>=2*p
            classes['r>=3p']+=1
        elif p>=3*r:
            assert s>=2*r
            classes['p>=3r']+=1
        else:
            assert p+s>r and r+s>p and s<2*min(p,r)
            g=p+s-r;E=p+g
            assert g>0 and g+s==2*p and E+r==s+2*p and 4*p-r-E==g
            if r>p:
                assert p<E<2*p and s+r>E
            else:
                assert g>=r and (g==r)==(p==r)
            classes['middle']+=1
    print('PASS auxiliary finite regression on the slope inequalities',dict(classes))
    if tamper:
        assert 2*3-4*2<0 # the coefficient bound can fail outside 2d<a
        print('REJECT extending 2a-4d>0 to a=3,d=2')
if __name__=='__main__':
    tamper='--tamper' in sys.argv
    pair_rules(tamper);sign_check(tamper);monomial_check(tamper)
    print('GATE finite checks PASS')
