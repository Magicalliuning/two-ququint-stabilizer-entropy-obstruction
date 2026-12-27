"""Exact total-degree bounds and leading tensor for FACTOR.md."""
import sys
from itertools import product
from math import factorial
from collections import Counter
if not __debug__:raise RuntimeError()
# Costs are pairs (coefficient of m, coefficient of D-nu).
P=[(i,i-1,0) for i in range(1,5)]
L=[(1,0,0),(2,0,1),(3,1,1)]
def derivative(d=1):return [(n-d,a,b) for n,a,b in P if n>=d]
def weights(tamper):
    # For each displayed product all terms reaching the top must pay m+3d.
    # P_i is differentiated once, P_ii twice. P^{-j}=P^{5-j}.
    terms=[
        [P,L,L,L],[derivative(),L,L],
        [derivative()]*2+[L]+[P]*4,
        [derivative()]*3+[P]*3,
        [derivative(2),L],[derivative(2),derivative()]+[P]*4]
    c=Counter()
    for i,p in enumerate(terms):
        for term in product(*p):
            n,a,b=map(sum,zip(*term))
            if n<8:continue
            assert a>=1 and 2*(a-1)+b>=3,(i,term)
            c[i]+=1
    print('PASS all high degree products at cost m+3d or above',dict(c))
    if tamper:
        # One early cubic with two quadratic factors already reaches degree 8.
        alt=[P,L,L,[(3,1,0)]]
        assert any(n>=8 and 2*a+b<5 for n,a,b in (map(sum,zip(*u)) for u in product(*alt)))
        print('REJECT a cubic remainder at m instead of m+d')
def top(tamper):
    from check_pivot import ring,add,sc,mul
    one,x,y,S,T,U,V,a,b,c=ring(3)
    W=add(mul(a,x,x),mul(b,x,y),mul(c,y,y))
    # T tracks powers of the quadratic perturbation. Keep T^2 only.
    P=add(one,x,mul(T,W))
    X=add(one,mul(T,add(sc(2,mul(a,x)),mul(b,y))))
    def at(o):
        r=mul(x,x,X,X,*([P]*o))
        return {t[3:4]+t[6:]:v for t,v in r.items() if t[:2]==(4,4) and t[3]<=2}
    assert at(4)=={(2,0,0,2):1},at(4)
    # The h-direction contraction is ordinary, not a Frobenius power.
    print('PASS X^4Y^4 in X^2 P_X^2/P first reaches T^2 * S_YY^2')
    if tamper:
        assert at(3)!={(2,0,0,2):1}
        assert all(m[-1] for m in at(4))
        print('REJECT wrong inverse and dropping the transverse square coefficient')
def low(tamper):
    # Compute centered moments over the full polynomial ring in an arbitrary
    # direction; P=1+X. Use the dual numbers to drop quadratic corrections squared.
    from check_pivot import ring,add,mul,sc
    # use S,T as parameters h_x,h_y and U as the coefficient of the quadratic part.
    one,x,y,S,T,U,V,a,b,c,d,e,f,l,u=ring(8)
    def trim(p):return {k:v for k,v in p.items() if k[4]<=1}
    def times(*args):return trim(mul(*args))
    def D(p):
        out={}
        for k,val in p.items():
            for j in (0,1):
                if k[j]:
                    t=list(k);t[j]-=1;t[j+2]+=1
                    if t[j+2]<5:
                        key=tuple(t);out[key]=(out.get(key,0)+k[j]*val)%5
        return {k:v for k,v in out.items() if v}
    P=add(one,x)
    L=add(a,mul(b,x),mul(c,y))
    Q=mul(U,add(mul(d,x,x),mul(e,x,y),mul(f,y,y)))
    # The potential derivative lambda / (1+X) also includes an arbitrary h_x.
    inv=times(P,P,P,P)
    g=add(L,Q,times(l,inv),sc(3,times(u,S,inv)))
    v=[one]
    for _ in range(4):v.append(add(times(g,v[-1]),times(u,D(v[-1]))))
    def H(n):
        ans={}
        for j in range(n+1):
            t=times(P,v[j])
            for _ in range(n-j):t=times(u,D(t))
            coeff=pow(2,n-j,5)*pow(factorial(n-j)*factorial(j),-1,5)
            ans=add(ans,sc(coeff,t))
        return ans
    cnt=[]
    # (coefficient index, precision in U, forbidden degree).
    for i,p,minimum in [(1,1,3),(2,2,5),(3,1,6),(4,2,8)]:
        h=H(i)
        assert all(k[4]>=p or sum(k[:2])<minimum for k in h)
        cnt.append(len(h))
    if tamper:
        assert any(sum(k[:2])>=3 and k[4]==1 for k in H(1))
        print('REJECT dropping the weight on a quadratic derivative')
    print('PASS centered operators for all four low-degree tests',cnt)
def kernel(tamper):
    # psi(S,XQ)=0 <=> S divides XQ in each component.
    # Verify a spanning set after the linear change S=XY.
    r=[]
    for axis in range(2):
        for i in range(4):
            j=3-i
            r.append([((1-j) if k==i+1 else 0) if not axis else ((i-1) if k==i else 0) for k in range(5)])
    from flint import nmod_mat
    assert nmod_mat(r,5).rank()==5
    assert all(all((a+b)%5==0 for a,b in zip(r[u],r[v])) for u,v in [(2,2),(5,5),(1,6)])
    # At X dividing S one quadratic component can indeed survive this linear test.
    if tamper:
        assert nmod_mat([r[2]],5).rank()==0
        print('REJECT a claimed injective map in the factor-aligned case')
    print('PASS dimension-three kernel for a nondegenerate binary quadratic')
if __name__=='__main__':
    t='--tamper' in sys.argv
    weights(t);top(t);low(t);kernel(t)
    print('FACTOR checks PASS')
