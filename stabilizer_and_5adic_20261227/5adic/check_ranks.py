"""RANK.md, exact rational bounds and enumeration of complementary planes.
No floating point or optimization. Run on <worker-node>.
"""
from itertools import product,combinations
from fractions import Fraction as F
from math import isqrt
from collections import Counter
import sys
if not __debug__:raise RuntimeError("use Python with assertions")
def up(x):
    a=10**12
    k=isqrt(x.numerator*a*a//x.denominator)
    assert F(k,a)**2<=x<F(k+1,a)**2
    return F(k+1,a)
def line(v):
    s=next(i for i in v if i)
    return tuple((i*pow(s,-1,5))%5 for i in v)
def sym(x,y):return (x[0]*y[2]-x[2]*y[0]+x[1]*y[3]-x[3]*y[1])%5
def plane(x,y):
    return frozenset([y]+[line(tuple((a+k*b)%5 for a,b in zip(x,y))) for k in range(5)])
def splits(tamper):
    L=sorted(set(line(v) for v in product(range(5),repeat=4) if any(v)))
    P=set(plane(x,y) for x,y in combinations(L,2) if sym(x,y))
    assert len(L)==156 and len(P)==650 and all(len(p)==6 for p in P)
    A=set()
    for p in P:
        q=frozenset(y for y in L if all(not sym(x,y) for x in p))
        assert q in P and p.isdisjoint(q)
        A.add(p|q)
    assert len(A)==325
    pairs=Counter(len(a&b) for a,b in combinations(A,2))
    assert set(pairs)=={0,2} and sum(pairs.values())==325*162
    assert {sum(x in a for a in A) for x in L}=={25}
    for x,y in combinations(L,2):
        assert sum(x in a and y in a for a in A)==(1 if sym(x,y) else 5)
    print('PASS 156 lines, 650 symplectic planes, 325 splits. Common lines',dict(pairs))
    def bound(pi,n):return F(1,13)+13*n*(pi-F(5,13))**2/(130+14*n)
    assert bound(F(1,2),1)==F(5,64)
    weaker=F(49,50)**2/2+F(1,50)**2/3
    assert bound(weaker,2)>F(49,625)
    print('PASS 2 rank-two splits',bound(F(1,2),2),'two 98% truncations',bound(weaker,2))
    if tamper:
        assert pairs[2] and pairs[0] and bound(weaker,1)<F(49,625)
        assert bound(F(97,100)**2/2+F(3,100)**2/3,2)<F(49,625)
        print('REJECT disjointness, one split and replacing 98% by 97%')
def matrix_units(tamper):
    # e_i (+) = (|i>+|-i>)/sqrt2, i=1,2.
    def orbit(i):return (i,-i%5) if i else (0,)
    def bare(i,j):
        c=Counter()
        for a,b in [(i,j)] if i==j else [(i,j),(j,i)]:
            for x,y in product(orbit(a),orbit(b)):c[3*(x+y)%5,3*(x-y)%5]+=1
        return c
    for i,j,k,l in [(1,1,1,0),(2,2,2,0),(1,2,1,2)]:
        g=bare(i,j)
        target={w:1 for a,b in ((k,l),(l,k)) for w in product(orbit(a),orbit(b))}
        assert g==target
        assert len(g)==2*len(orbit(k))*len(orbit(l))
    assert bare(0,0)=={(0,0):1}
    for j in (1,2):
        assert bare(0,j)=={w:1 for w in product(orbit(3-j),repeat=2)}
    # In the parity-minus block, enumerate the ordered symplectic phases in M^2.
    for s in range(1,5):
        W=[(0,0),(1,0),(4,0),(0,s),(0,-s)]
        H=Counter(3*(a*d-b*c)%5 for (a,b),(c,d) in product(W,repeat=2))
        assert H[0]==17 and sorted(H.values())==[4,4,17]
    if tamper:
        assert bare(1,2)!={(a,b):1 for a,b in product(orbit(1),repeat=2)}
        assert bare(0,1)!={(a,b):1 for a,b in product(orbit(1),repeat=2)}
    print('PASS center/relative parity units and the noncollinear sign obstruction')
def rankcase(pi,target,tamper):
    c=F(5,13)
    lower=lambda y: F(1,13)+F(13,144)*(y-c)**2
    assert pi>=F(497,1000) and lower(F(52,100))>target
    res=target-lower(pi)
    V=15*res+F(25,24)*(pi-F(1,2))**2
    # Quadratic in pi has a negative slope at the smallest allowed pi.
    assert -15*F(13,72)*(pi-c)+F(25,12)*(pi-F(1,2))<0
    assert -15*F(13,144)+F(25,24)<0
    assert V<=F(9,1600)
    assert F(1,16)-F(9,100)**2>up(V/2)
    assert 4*(F(1,16)-F(15,100)**2)**2>V
    assert V*(2/F(34,100)**2+22/F(40,100)**2)<1
    e=V/(5*F(34,100)**2)
    assert e<F(1,100)<F(1,50)
    for _ in range(10):
        M=F(1,2)-up(5*e/3)
        assert M>0
        e=min(e,V/(5*M*M))
    delta=e+F(1,2)-pi
    E=delta+e/2
    op=up(F(76,900)+up(res))
    err=up(res)+2*op*up(E)+E
    lb=F(3,4)*(1-delta)**2/up(F(45))
    assert err<lb
    print('PASS pi >=',pi,'P >',target,'V <=',V,'e <',up(e*e),'delta <=',up(delta*delta),'upper',up(err*err),'lower >',1/up(1/(lb*lb)))
    if tamper:
        assert up(res)+2*op*up(2*delta)+2*delta>=lb
        assert F(3,4)*(1-delta)**2/up(F(90))<err
        print('REJECT replacing the E loss by the coarse two-copy loss or halving squared gap')
if __name__=='__main__':
    flag='--tamper' in sys.argv
    splits(flag);matrix_units(flag)
    rankcase(F(1,2),F(157,2000),flag)
    rankcase(F(497,1000),F(49,625),flag)
    print('RANK PASS')
