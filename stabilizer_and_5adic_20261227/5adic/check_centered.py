"""<worker-node>, exact checks for CENTERED.md. No numerical rank tests."""
import sympy as S
import sys
from itertools import product
if not __debug__:raise RuntimeError('assertions required')

def run(tamper):
    x=S.symbols('x:5');y=S.symbols('y:5')
    def det(i,j):return x[i%5]*y[j%5]-x[j%5]*y[i%5]
    a=[det(i,i+1)for i in range(5)]
    b=[det(i,i+2)for i in range(5)]
    for i in range(5):
        assert S.expand(a[i]*a[(i+2)%5]-b[i]*b[(i+1)%5]-b[(i+3)%5]*a[(i+1)%5])==0
        t=det(i,i+1)*det(i,i+3)-det(i+2,i-1)*det(i+2,i+1)
        assert S.expand(t+a[i]*b[(i+3)%5]-a[(i+1)%5]*b[(i+2)%5])==0
        assert S.expand(sum(det(i,j)for j in range(5))-a[i]-b[i]+a[i-1]+b[i-2])==0
        if tamper:assert S.expand(t+a[i]*b[(i+3)%5]+a[(i+1)%5]*b[(i+2)%5])!=0
    z,c=S.symbols('z c')
    phi=1+z+z**2+z**3+z**4
    assert S.cancel((z-z**(-2))/(1-z**(-1))-(1+z+1/z))==0
    assert S.rem(S.expand(z**2*((1+z+1/z)**2-(1+z+1/z)-1)),phi,z)==0
    assert S.cancel(-c/2-1/(2*c**3)-1/c+(c**2+1)**2/(2*c**3))==0
    print('PASS all five Pluecker and symmetry signs, cyclic recurrence, nonconstant Fourier energy')
    # All set partitions compatible with equality of adjacent unordered pairs.
    P=[]
    for u in product(range(5),repeat=5):
        if u[0] or any(u[i]>max(u[:i])+1 for i in range(1,5)):continue
        v=[sorted((u[i-1],u[(i+1)%5])) for i in range(5)]
        if all(u[i]!=u[j] or v[i]==v[j] for i in range(5)for j in range(i)):
            P.append(u)
            if len(set(u))<5:
                assert any(all(u[(m+i)%5]==u[(m-i)%5]for i in range(5))for m in range(5))
    assert sorted(len(set(u))for u in P)==[1,3,3,3,3,3,5]
    assert S.factor(c**6-c)==c*(c-1)*(c**4+c**3+c**2+c+1)
    assert S.Poly(phi,z,modulus=2).is_irreducible
    print('PASS compatible equality partitions',len(P),'including five reflected triples; Phi_5 irreducible mod 2')
    A=S.symbols('A:5');B=S.symbols('B:5')
    def tables(X,Y):
        return [(Y[j]*X[(j+1)%5],Y[(j+2)%5]*X[j-1])for j in range(5)]
    def reflect(m):
        return tables([B[(m-j)%5]for j in range(5)],[A[(m-j)%5]for j in range(5)])
    expect=[tables(A,B)[-j]for j in range(5)]
    assert reflect(1)==expect
    if tamper:assert all(reflect(i)!=expect for i in [0,2,3,4])
    print('PASS both reflected products including half-step centering')
    if tamper:
        assert S.rem(S.expand(z**2*((1+z+1/z)**2+(1+z+1/z)-1)),phi,z)!=0
        assert not S.Poly(phi,z,modulus=11).is_irreducible
        assert S.expand((c**6-c).subs(c,-1))!=0
        print('REJECT wrong Pluecker sign, wrong recurrence polynomial, prime 11 and negative scale')
    print('CENTERED PASS')
if __name__=='__main__':run('--tamper' in sys.argv)
