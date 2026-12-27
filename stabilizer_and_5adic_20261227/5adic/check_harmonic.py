"""<worker-node>. Exact harmonic exclusion for the genuine Round 60 adjacent-product matrix.
No solver. Integer cyclotomic expansion, rational inequalities, and 6188 scalar tests.
"""
from itertools import product
from collections import Counter
from fractions import Fraction as F
from math import isqrt
import sys
if not __debug__:raise RuntimeError("assertions required")
def coeff(q,bad=False):
    # Z[zeta5][x,y,X,Y], X=conj(x), Y=conj(y).
    # Store number of x and X, with total degrees 2 and 4 respectively.
    result=Counter()
    for j in range(5):
        idx=[j-1,j+1]+[k for k in range(5) if k!=j]
        for s in product([1,-1],repeat=6):
            a=s[:2].count(1);b=s[2:].count(1)
            e=sum(w*i*(1 if l<2 or bad else -1) for l,(i,w) in enumerate(zip(idx,s)))
            result[a,b,q*e%5]+=1
    def reduce(C):
        return {(i,j,k):C[i,j,k]-C[i,j,4] for i,j,k in product(range(3),range(5),range(4)) if C[i,j,k]!=C[i,j,4]}
    target=Counter({(2,3,0):-5,(0,1,0):-5,(1,2,2*q%5):5,(1,2,-2*q%5):5})
    return reduce(result)==reduce(target)
def gaps():
    eps=F(1,2000000)
    # Uniform approximation for a single column. Two possible sizes of the maximal coefficient.
    b=400
    r=F(1)
    sequence=[]
    for _ in range(9):
        A=8*(1+r+F(1,b))**5
        a=(A.numerator+A.denominator-1)//A.denominator
        sequence.append(a);r=min(r,F(a,b))
    assert a<=10
    assert 5*F(1,3)**2<F(389,411)**4
    assert 24*11*eps<F(1,1000)
    g=(2*b+1)*eps
    assert 10*g*g+2*g+(10*g+12*g*g)**2<F(1,1000)
    assert F(5,2)*eps/26==F(1,20800000)
    print('PASS large-coefficient iteration',sequence,'small and large probability errors < 1/1000')
def comps(n,d):
    if d==1:yield (n,);return
    for j in range(n+1):
        for r in comps(n-j,d-1):yield (j,)+r
def boxes(err):
    D=10**50
    def rt(t):return isqrt(max(0,t.numerator*D*D//t.denominator))
    roots={}
    for m in range(13):
        for j in range(13-m):
            t=F(m+5*j,260);q=F(3,13)*err
            a=rt(t-q);b=rt(t+q)+1
            assert F(a,D)**2<=max(0,t-q) and F(b,D)**2>t+q
            roots[m,j]=a,b
    counts=[0]*4
    for m,*n in comps(12,6):
        counts[0]+=1
        a,b=zip(*(roots[m,j] for j in n))
        if not sum(a)<=D<=sum(b):continue
        counts[1]+=1
        for k in (1,2):
            if not 26*sum(x*a[(i+k)%5]for i,x in enumerate(a))<=5*D*D<=26*sum(x*b[(i+k)%5]for i,x in enumerate(b)):break
            counts[k+1]+=1
    assert counts[0]==6188
    print('boxes',err,'total, normalization, lag one, lag two',counts)
    return counts
def main(tamper):
    for i in range(1,5):
        assert coeff(i)
        if tamper:assert not coeff(i,True)
    print('PASS cyclotomic ordered expansion in all four frequencies')
    gaps();a=boxes(F(1,1000));assert a[-1]==0
    if tamper:
        assert a[1]>0 and boxes(F(3,2000))[-1]>0
        print('REJECT wrong conjugation, dropping correlations, increasing allowed error')
    print('HARMONIC PASS')
if __name__=='__main__':main('--tamper' in sys.argv)
