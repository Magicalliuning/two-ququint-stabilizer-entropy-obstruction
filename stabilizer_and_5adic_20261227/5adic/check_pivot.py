"""Finite leading equations in the unequal two-direction modulation argument."""
import sys
from math import factorial
from itertools import product
from collections import defaultdict
if not __debug__:raise RuntimeError('assertions required')
# Ring F5[X,Y,S,T,U,V]/(X^5,...,V^5), with arbitrary polynomial parameters.
def add(*args):
    m=defaultdict(int)
    for p in args:
        for k,v in p.items():m[k]+=v
    return {k:v%5 for k,v in m.items() if v%5}
def mul(*args):
    r=args[0]
    for p in args[1:]:
        d=defaultdict(int)
        for u,v in r.items():
            for a,b in p.items():
                c=tuple(x+y for x,y in zip(u,a))
                if max(c[:6])<5:d[c]+=v*b
        r={u:v%5 for u,v in d.items() if v%5}
    return r
def sc(v,r):return {a:b*v%5 for a,b in r.items() if b*v%5}
def ring(n):
    zero=(0,)*(6+n)
    return [{zero:1}]+[{zero[:i]+(1,)+zero[i+1:]:1} for i in range(6+n)]
def E(one,p):
    r=q=one
    for j in (1,2,3,4):
        q=mul(q,p)
        r=add(r,sc(pow(factorial(j),-1,5),q))
    return r
def pack(one,x,y,S,T,P):
    u=mul(P,E(one,mul(x,S)),E(one,mul(y,T)))
    Q={(0,0)+t[2:]:v for t,v in u.items() if t[:2]==(4,4)}
    m=mul(Q,{k:v*(-1)**sum(k[2:6]) for k,v in Q.items()})
    r=defaultdict(dict)
    for k,v in m.items():r[k[2:6]][k[6:]]=v
    return dict(r)
def negative(base=1):
    # Potential Y^3 + sum c_ij X^i Y^j, X^5 interpreted as the non-exact
    # form X^4 dX. An X Y^2 term was removed by Y -> Y + u X.
    ij=[(2,1),(3,0),(2,2),(3,1),(4,0),(3,2),(4,1),(5,0),(4,2)]
    one,x,y,S,T,U,V,*pars=ring(len(ij))
    p,q={},sc(3,mul(y,y))
    for (i,j),a in zip(ij,pars,strict=True):
        p=add(p,sc(1 if i==5 else i,mul(a,*([x]*(i-1)+[y]*j))))
        if j:q=add(q,sc(j,mul(a,*([x]*i+[y]*(j-1)))))
    H=mul(add(one,sc(base,x)),E(one,mul(U,p)),E(one,mul(V,q)))
    return pack(one,x,y,S,T,H)
def natural(base=1):
    one,x,y,S,T,U,V,b,c,d=ring(3)
    def amp(sign):
        a=add(x,sc(3*sign,U));t=add(y,sc(3*sign,V))
        A=add(one,sc(base,a))
        F=add(mul(t,t,t),mul(b,t,a,a),mul(c,t,a,a,a),mul(d,t,a,a,a,a))
        return mul(A,A,A,E(one,sc(sign,F)))
    return pack(one,x,y,S,T,mul(amp(1),amp(-1)))
def polynomials(P,x):
    import sympy as s
    return [sum(c*s.prod(a**n for a,n in zip(x,m)) for m,c in row.items()) for row in P.values()]
def check(tamper):
    import sympy as s
    p=negative();x=s.symbols('b c d e f g h i j')
    F=polynomials(p,x)
    G=s.groebner(F,*x,modulus=5,order='grlex')
    powers=[]
    for y in x:
        a=next(k for k in range(1,21) if G.contains(y**k))
        powers.append(a)
    print('PASS negative face',len(p),len(G),powers)
    q=natural();u=s.symbols('p q r')
    H=s.groebner(polynomials(q,u),*u,modulus=5,order='grlex')
    print('natural',len(q),len(H),list(H)[:12])
    assert H.contains(s.Integer(1))
    print('PASS natural face')
    if tamper:
        # P=1 can retain a binary cubic with a double root in the negative face.
        # Reference potential Y^3 + b X^2Y + c X^3 has discriminant b^3-2c^2
        # modulo five, so use (b,c)=(2,2).
        def holds(R,vals):
            from math import prod
            return all(sum(c*prod(a**n for a,n in zip(vals,m)) for m,c in row.items())%5==0 for row in R.values())
        assert holds(negative(0),[2,2]+[0]*7)
        assert not holds(p,[2,2]+[0]*7)
        assert holds(natural(0),[0]*3)
        assert not holds(q,[0]*3)
        print('REJECT discarding linear weight from either face')
if __name__=='__main__':
    check('--tamper' in sys.argv)
    print('PIVOT checks PASS')
