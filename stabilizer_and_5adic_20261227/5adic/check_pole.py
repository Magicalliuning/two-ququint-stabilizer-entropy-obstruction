"""Exact finite polynomial and height checks for POLE.md. Run under guard.sh on <worker-node>."""
from itertools import product,combinations,permutations
from math import factorial,comb
from collections import Counter
import sys
if not __debug__:raise RuntimeError('assertions required')
def mul(a,b):
    z=Counter()
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            if i+j<5:z[i+j]+=x*y
    return tuple(z[i]%5 for i in range(5))
def poly(x=1):return (1,x,0,0,0)
def pwr(a,n):
    v=poly(0)
    for _ in range(n):v=mul(v,a)
    return v
def axis(tamper):
    # With A=1+uX the logarithmic residual is u/A-u.  The scalar
    # gamma is an indeterminate and contributes homogeneously.
    for u in range(1,5):
        A=poly(u)
        n=tuple(((-1)**i*u**(i+1) if i else 0)%5 for i in range(5))
        assert mul(n,A)==(0,-u*u%5,0,0,0)
        coeff=[mul(A,pwr(n,j))[4]*pow(factorial(j),-1,5)%5 for j in range(5)]
        assert coeff[:2]==[0,0] and coeff[2]==3*u**6%5
        assert factorial(4)*n[4]%5==-u**5%5
        assert sum((-1)**j*coeff[j]*coeff[4-j] for j in range(5))%5==4*u**12%5
    if tamper:
        z=list(coeff);z[2]=0
        assert sum((-1)**j*z[j]*z[4-j] for j in range(5))%5==0
        print('REJECT erased second term')
    print('PASS axis coefficient identities and fourth derivatives')
def cycle(tamper):
    # Coefficients of prod_{m=0}^4 sum_{r=0}^4 binom(m,r) Z_r, grouped by total order.
    v=Counter()
    for a in product(range(5),repeat=5):
        f=1
        for m,r in enumerate(a):f=f*comb(m,r)%5
        v[tuple(sorted(a))]+=f
    assert v[0,0,0,0,0]%5==1
    assert all(not val%5 for a,val in v.items() if 0<sum(a)<4)
    assert any(val%5 for a,val in v.items() if sum(a)==4)
    assert [sum(comb(i,j) for i in range(5))%5 for j in range(5)]==[0,0,0,0,1]
    if tamper:
        assert sum(comb(i,0) for i in range(4))%5!=0
        print('REJECT four instead of five translates')
    print('PASS 3125 cyclic product terms; trace begins at four differences')
def exp_rule(tamper):
    # Direct expansion in variables a,b,c modulo total degree five.
    # Verify E(a)E(b)E(c)E(-a-b-c)=1 through degree 4.
    v=Counter()
    for i,j,k in product(range(5),repeat=3):
        if i+j+k>4:continue
        for x,y,z in product(range(5),repeat=3):
            d=x+y+z
            if i+j+k+d>4:continue
            f=1
            for a in [i,j,k,x,y,z]:f=f*factorial(a)%5
            v[i+x,j+y,k+z]+=(-1)**d*pow(f,-1,5)
    assert all(val%5==int(not sum(a)) for a,val in v.items())
    # Elementary inequality 4 k floor((j-1)/4)>j r for k>2r.
    for j in range(5,17):assert 8*((j-1)//4)>=j
    if tamper:
        assert 8*((8-1)//4)==8 # strict inequality k>2r matters
        assert sum(1 for i in [1,1,1,0])%5!=0
        print('REJECT noncancelling linear sum; boundary k=2r gives no strict margin')
    print('PASS truncated exponential law and degree budgets')
def classes():
    L=[(i,j) for i,j in product(range(5),repeat=2) if (i,j)<(-i%5,-j%5)]
    D=Counter()
    for m in [5,10]:
        for T in combinations(L,m):
            a,b,c=(sum(x**i*y**(2-i) for x,y in T) for i in range(3))
            t=(b*b-a*c)%5
            D[0 if not t else 1 if t in (1,4) else -1]+=1
    assert D=={0:198,1:540,-1:120}
    print('PASS quadratic discriminants, degenerate/split/nonsplit',D[0],D[1],D[-1])
def heights(stop):
    for e in range(3,stop+1,2):
        rows=[]
        for a in range(1,e):
            b=e-a
            if 2*b<=3*a:continue
            choices=set()
            if a%2:
                for q in range(a+2,b,2):
                    if 2*(b-q)<a:continue
                    for k in range(q,min(b,q+a),2):
                        if (b-k)%10!=5 or 2*k<=3*a:continue
                        choices.add((k,b-k))
            rows.append((a,sorted(choices)))
        if e<=7:assert not any(s for a,s in rows)
        if e==9:assert rows==[(1,[(3,5)]),(2,[]),(3,[])]
        print('e',e,rows)
if __name__=='__main__':
    t='--tamper' in sys.argv
    axis(t);cycle(t);exp_rule(t);classes();heights(23)
    print('POLE checks PASS')
