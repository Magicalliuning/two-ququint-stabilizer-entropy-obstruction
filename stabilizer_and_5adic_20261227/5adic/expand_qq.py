from check_pivot import *
def pow_(one,x,n):return mul(one,*[x]*n)
def aq(terms,base=0):
    one,x,y,S,T,U,V,*pars=ring(len(terms))
    L=add(one,x,sc(base,mul(y,y)))
    p=add(mul(x,x),sc(-1,mul(x,x,x)),mul(x,x,x,x));q={}
    for (i,j),a in zip(terms,pars):
        if i:p=add(p,sc(i,mul(a,*([x]*(i-1)+[y]*j))))
        if j:q=add(q,sc(1 if j==5 else j,mul(a,*([x]*i+[y]*(j-1)))))
    A=mul(L,E(one,mul(U,p)),E(one,mul(V,q)))
    return pack(one,x,y,S,T,A)
def gb(P,alpha):
    import sympy as s
    x=s.symbols(' '.join(alpha))
    F=polynomials(P,x)
    print('P',len(P),sum(len(i) for i in P.values()),flush=True)
    G=s.groebner(F,*x,modulus=5,order='grlex')
    print(len(G),list(G)[-12:])
    for y in x:
        print(y,next((k for k in range(1,15) if G.contains(y**k)),None),end=' ')
    print()
if __name__=='__main__':
    terms=[(2,1),(1,2),(0,3),(1,3),(0,4),(0,5)]
    gb(aq(terms),'abcdef')
