"""Exact single-mode order-3 wedge marginal in Z[w,theta], w^5=theta^3=1."""
import sys

def check(b,s):
    if not b:
        raise ValueError(s)

# w^i theta^j, j=0,1 and i=0,...,3.  The field is Q(zeta_15).
def root(i,j=0):
    return tuple((int(i%5==a)-int(i%5==4))*(int(j%3==b)-int(j%3==2))
                 for b in range(2) for a in range(4))
one=root(0)
zero=(0,)*8
def add(*zs):
    return tuple(map(sum,zip(*zs))) if zs else zero
def sc(m,z):
    return tuple(m*v for v in z)
def sub(x,y):
    return add(x,sc(-1,y))
def product(z,w):
    return add(*(sc(a*b,root(i%4+j%4,i//4+j//4))
                for i,a in enumerate(z) for j,b in enumerate(w) if a and b))
def bar(z):
    return add(*(sc(a,root(-(i%4),-(i//4))) for i,a in enumerate(z) if a))
labels=range(5)
def mat(f):
    return [[f(i,j) for j in labels] for i in labels]
def times(A,B):
    return mat(lambda i,j:add(*(product(A[i][k],B[k][j]) for k in labels)))
def adj(A):
    return mat(lambda i,j:bar(A[j][i]))
def trace(A):
    return add(*(A[i][i] for i in labels))
def scale(m,A):
    return mat(lambda i,j:sc(m,A[i][j]))
def diag(m):
    return mat(lambda i,j:sc(m*int(i==j),one))
def verify(error=0):
    r=add(one,sc(2,root(1)),sc(2,root(-1)))
    check(product(r,r)==sc(5,one),'square root')
    M=mat(lambda i,j:product(sc(-1,r),root(i*j+(3+int(error==1))*i**2)))
    Mt=adj(M)
    check(times(M,Mt)==diag(25),'unitarity')
    check(times(M,M)==scale(5,Mt),'cube')
    for k in range(3):
        L=mat(lambda i,j:add(sc(5*int(i==j),one),
                      product(root(0,-k),M[i][j]),product(root(0,k),Mt[i][j])))
        check(adj(L)==L and times(L,L)==scale(15,L),'spectral projector')
        m=1 if k==0 else 2
        check(trace(L)==sc(15*m,one),'multiplicity')
        def wedge(u,v):
            def get(a,b):
                return L[a%5][b%5]
            def term(x):
                a=product(get(x+u,x+v),get(x-u,x-v))
                b=product(get(x+u,x-v),get(x-u,x+v))
                return sub(a,b) if error!=2 else add(a,b)
            return add(*(term(x) for x in labels))
        K=mat(wedge)
        D=2*15**2
        check(trace(K)==sc(D*(m-1),one),'wedge trace')
        check(adj(K)==K and all(add(K[i][j],K[-i%5][j])==zero for i in labels for j in labels),'odd marginal')
        c=5+int(error==3)
        check(sc(9,trace(times(K,K)))==sc(c*D**2*(m-1),one),'wedge purity')
        if not error:
            print('eigenvalue theta^%d dim=%d; K trace=%d purity=%d/9'%(k,m,m-1,5*(m-1)))
    check(23*625>49*288,'comparison')
    if not error:
        print('order-3 with fixed plane PASS, P >= 23/288 > 49/625')
if __name__=='__main__':
    verify()
    if '--tamper' in sys.argv:
        for i in range(1,4):
            try:
                verify(i)
            except ValueError as e:
                print('REJECT',e)
            else:
                raise RuntimeError('tamper accepted')
