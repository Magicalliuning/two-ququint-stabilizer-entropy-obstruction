"""Exact finite identities for TRACE.md. Only the order inequalities are
illustrated by a bounded regression; proof for all orders is in the text."""
from fractions import Fraction as Q
from itertools import product,combinations
from collections import Counter
from math import comb
import sys
if not __debug__:raise RuntimeError('assertions required')
def ad(tamper):
    # L and R mean left and right multiplication by Z.  For each total
    # degree <=4 check log(1+(L-R)/(1+R))=log(1+L)-log(1+R).
    def calc(sign):
        c=Counter()
        for j in range(1,5):
            for m in range(5-j):
                weight=Q((-1)**(j-1+m)*comb(j+m-1,m),j)
                if j==4:weight*=sign
                for r in range(j+1):
                    c[j-r,m+r]+=weight*comb(j,r)*(-1)**r
        return {i:v for i,v in c.items() if v}
    wanted={}
    for j in range(1,5):
        wanted[j,0]=Q((-1)**(j-1),j);wanted[0,j]=-wanted[j,0]
    assert calc(1)==wanted
    if tamper:
        assert calc(-1)!=wanted
        print('REJECT flipped operator fourth power')
    print('PASS commutator identity up to degree 4 over Q')
def centered(tamper):
    import sympy as s
    x,t,h=s.symbols('x t h')
    P=s.Function('P')(x);g=s.Function('g')(x);G=s.Function('G')(x)
    v=s.S(1);terms=[v]
    for j in range(3):
        v=s.expand(g*v+t*s.diff(v,x));terms.append(v)
    def H(j):
        return sum(s.binomial(j,i)*(-t/2)**(j-i)*s.diff(P*terms[i],x,j-i) for i in range(j+1))
    # Gauge is applied after the two operators.  Here G''=0.
    M=g-G-t*s.diff(P,x)/(2*P)
    B=s.diff(P,x,2)/P-(s.diff(P,x)/P)**2
    diff=lambda u:s.cancel(u.subs(s.diff(G,x,2),0))
    a=[sum(s.binomial(j,i)*(-G)**(j-i)*H(i) for i in range(j+1)) for j in range(4)]
    for j,b in enumerate([P,P*M,P*(M*M+t*t*B/4),P*(M**3+t*t*(3*M*B+s.diff(M,x,2))/4)]):
        assert diff(a[j]-b)==0
    y=s.Function('n')(x)
    correction=P*(3*y*B+s.diff(y,x,2))
    reduced=P*y*(4*s.diff(P,x,2)/P-3*(s.diff(P,x)/P)**2)
    deriv=s.diff(P*s.diff(y,x)-s.diff(P,x)*y,x)
    assert s.cancel(correction-reduced-deriv)==0
    if tamper:
        assert diff(a[3]-P*(M**3+t*t*(3*M*B-s.diff(M,x,2))/4))!=0
        assert s.cancel(correction-reduced+deriv)!=0
        print('REJECT wrong centered coefficient and sign in the derivative identity')
    print('PASS gauged centered coefficients 0..3 and trace of correction modulo a derivative')
def pairs(d):
    return [(i,j) for i in range(d+1) for j in range(d+1-i)]
def top(*ab):
    return all(sum(row)%5==4 for row in zip(*ab))
AB=(1,1);A=(1,0);B=(0,1);O=(0,0)
def curl(tamper):
    # All possible output terms of Psi(AB,Z); translations by A^5 and B^5
    # preserve a unit coefficient and are tracked by exponents mod five.
    def inputs(i,j):
        return ([('X',x,y,(1-y)%5) for x,y in pairs(4) if (x+1)%5==i and y==j and (1-y)%5]
             +[('Y',x,y,(x-1)%5) for x,y in pairs(4) if x==i and (y+1)%5==j and (x-1)%5])
    assert all(inputs(x+1,0)==[('X',x,0,1)] for x in range(1,4))
    # For x=0 there is also a possible Y[1,4], but i=1 kills it.
    assert inputs(1,0)==[('X',0,0,1)]
    for y in (2,3,4):
        assert inputs(1,y)==[('X',0,y,(1-y)%5)]
    assert inputs(0,0)==[('X',4,0,1),('Y',0,4,4)]
    if tamper:
        assert len(inputs(0,0))==2
        assert inputs(1,1)==[]
        print('REJECT treating A^4 as forced zero or B as restricted by curl')
    print('PASS all forbidden coefficients in the truncated curl including possible wraps')
def traces(tamper):
    # Half-a units of lower valuation. A weight >=3 is above J.
    # Remainder Z below a needs A^iB^j (i,j>=1), B or A^4.
    low=[(i,j) for i,j in pairs(4) if i*j]+[B,(4,0)]
    high=[ij for ij in pairs(4) if ij not in [(0,3),(0,4)]]
    # M = PL + lambda B + Z.  Collect PL and expand the other summands.
    zsets=[[B],low,high];L=pairs(1);T=pairs(3)
    Pset=[AB]+T
    nt=Counter()
    for ps in Pset:
        for l in product(L,repeat=3):
            assert not top(ps,*l);nt['PL^3']+=1
    for n in (1,2,3):
        for z in product(range(3),repeat=n):
            for ep in range(3):
                for th in range(2):
                    if sum(z)+ep+2*th>=3 or (n==1 and (ep or th)):continue
                    sets=[L]*(3-n)+[zsets[i] for i in z]+[T]*th
                    k=n-1+ep+th
                    for terms in product(*sets):
                        assert not top(*terms,(-k,-k)),(n,z,ep,th,terms)
                        nt['L^%d Zall^%d'%(3-n,n)]+=1
    # M itself at the three filtration levels.
    msets=[[(i+1,j+1) for i,j in L]+[B],low+L,high]
    # At weight two the term T*L is also needed; arbitrary quartics
    # are safe for this correction.
    msets[2]=pairs(4)
    for cost,ms in enumerate(msets):
        for m in ms:
            for ep in range(3-cost):
                for th in range(2):
                    if cost+ep+2*th>=3:continue
                    for t in (T if th else [O]):
                        k=ep+th
                        assert not top(m,(-2-k,-k),t),(m,ep,th,t)
                        nt['B^2/P^2']+=1
    for m in msets[0]:
        for x,y in T:
            if x:
                assert not top(m,(x-1,y),(-2,-1))
                nt['BT_X/(AB)^2']+=1
            if x>=2:
                assert not top(m,(x-2,y),(-1,-1))
                nt['T_XX/(AB)']+=1
    if tamper:
        # Each altered assumption creates a monomial that can reach top.
        assert top(B,(0,3),(0,1),(-1,-1))
        assert top(B,(0,4),O,(-1,-1))
        assert top(B,(2,0),B,(-3,-3))
        assert top((1,4),(-2,0))
        print('REJECT allowing B^3, B^4, early A^2 or a fifth degree term of M')
    print('PASS exact exponents for cubic and centered correction',dict(nt),'total',sum(nt.values()))
def derivatives(tamper):
    from check_gate import coefficient,signs,det,matrix
    count=full=0
    for m in (5,10):
        for s in combinations(range(12),m):
            f=signs(s)
            # Matrix of the homogeneous derivative R_6 -> R_5.
            F=lambda x,y:coefficient(f,x,y) if max(x,y)<=4 else 0
            mat=[((i+1)*F(i+1,5-i)%5,(6-i)*F(i,6-i)%5) for i in range(1,5)]
            if det(matrix(f)):
                assert any(det([u,v]) for u,v in combinations(mat,2));full+=1
            if any(any(row) for row in mat):
                assert any(det([u,v]) for u,v in combinations(mat,2));count+=1
    assert (count,full)==(840,660)
    print('PASS full derivative rank whenever a sixth term occurs; counted',count,'nondegenerate',full)
    if tamper:
        zero=[(0,0)]*4
        assert not any(det([u,v]) for u,v in combinations(zero,2))
        print('REJECT zero leading degree six')
def slopes():
    # Exact integral test of all endpoints for sample heights, q and d near
    # the lower bounds.  No bound on a is used in the proof.
    count=0
    for a in range(1,90,2):
        for w in range(0,a,2):
            for q in range(a+2,3*a+3,2):
                k=q+w;sg2=2*k-3*a;dd=q-a
                if sg2<=0:continue
                assert sg2!=2*dd and k-2*a<dd
                assert (w*2>a)==(sg2>2*dd)
                if w*2<a:
                    assert 3*a+6*w<6*a and 3*a+2*w<4*a
                    for p in range(1,max(sg2,2)+2):
                        r=min(3*p-1,(3*sg2-1)//2)
                        J=r+6*a-3*k
                        assert 2*J<3*a and J<p+3*a-k
                        if J>=0:count+=1
    print('PASS finite check of slope endpoints',count)
if __name__=='__main__':
    t='--tamper' in sys.argv
    ad(t);centered(t);curl(t);traces(t);derivatives(t);slopes()
    print('TRACE checks PASS')
