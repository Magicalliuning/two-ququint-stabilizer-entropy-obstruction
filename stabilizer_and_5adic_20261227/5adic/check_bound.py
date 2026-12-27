#!/usr/bin/env python3
"""Exact comparison of the purity polynomial and rational SOS. No third-party imports."""
from check3 import *
def purity676(n):
    # 676 times the unnormalized purity, from all 625 entries of B^*B
    R=poly()
    for u,v in product(G,repeat=2):
        h=hcoef(n,u,v)
        for (a,b),c in h:
            for (i,j),d in h:term(R,mon(a,j),mon(b,i),mul(c,conj(d)),1)
    for i,m in S(n,4).items():term(R,i,i,(52,0),m)
    return R
def computed(n,D,o):
    ms=S(n,4)
    P=poly()
    ns=gram(P,n,o['squares'],1)
    P,ng=average(n,P,ms)
    den=2*D**2*ng
    L=Fraction(o['target'],10**9)
    R=poly()
    factor=den*676*L.denominator
    for i,m in ms.items():
        term(R,i,i,(L.numerator,0),m*676*den)
    for (i,j),z in P.items():
        term(R,i,j,z,676*L.denominator)
    for (i,j),z in purity676(n).items():
        term(R,i,j,z,-den*L.denominator)
    groups=Counter()
    for (i,j),z in R.items():
        assert tuple(R.get((j,i),(0,0)))==conj(z)
        groups[ms[i]*ms[j]]+=size2(z)
    return sum(Fraction(x,m*factor**2) for m,x in groups.items()),ns,len(R)
def verify(n):
    with gzip.open('bound%d.json.gz'%n,'rt') as f:o=json.load(f)
    assert (o['n'],o['D'],o['t'])==(n,2**40,4)
    assert o['target']==(76960000 if n==9 else 79000000)
    L=Fraction(o['target'],10**9)
    E,ns,m=computed(n,o['D'],o)
    print('sector',n,'target',L,'squares',ns,'entries',m,flush=True)
    print('squared residual',E)
    assert E<Fraction(1,10**10)
    # Any alteration of the target by >=1/1000 must break this bound by the reverse triangle inequality.
    print('certified strict lower',L-Fraction(1,10**5))
    if '--tamper' in sys.argv:
        o['target']+=10**6
        E2=computed(n,o['D'],o)[0]
        assert E2>Fraction(1,10**10)
        print('REJECTED shifted target')
    print('PASS',n,flush=True)
if __name__=='__main__':
    for n in [8,9]:verify(n)

