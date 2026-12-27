from check_flow import *
from flint import fq_default_ctx
def ind(x):
    return [1-x**4,4*x**3,-6*x*x,4*x,-1]
def test():
    k=fq_default_ctx(5,2,'x')
    h=k.gen()
    allv=[k(i)+h*j for i,j in product(range(5),repeat=2)]
    for t,n in representatives():
        def f(x,y):return -1 if V.index(rep(x,y)) in t else 1
        d=[(x,y,f(x,y)) for x,y in product(range(5),repeat=2)]
        A,B,C=[sum(x**i*y**(2-i)*z for x,y,z in d)%5 for i in (2,1,0)]
        lines=[(s,k(1)) for s in allv]+[(k(1),k(0))]
        for l,m in lines:
            if A*l*l+2*B*l*m+C*m*m!=k(0):continue
            def cf(a,b,g):
                return sum(ind(x)[a]*ind(y)[b]*z*g(x,y) for x,y,z in d)
            g=lambda x,y:(l*x+m*y)**3
            d1,d2=cf(3,4,g),cf(4,3,g)
            w=pow((A*C-B*B)%5,-1,5)
            u,v=w*(d2*B-d1*C),w*(B*d1-A*d2)
            g1=lambda x,y:(l*x+m*y)**3+u*x+v*y
            assert cf(3,4,g1)==k(0) and cf(4,3,g1)==k(0)
            p=[cf(j,5-j,g1) for j in range(1,5)]
            g2=lambda x,y:g1(x,y)**2
            p2=[cf(i,j,g2) for i,j in product(range(5),repeat=2) if i+j>=4 and not (i+j)%2]
            zero=k(0); S=[zero]+[cf(i,6-i,lambda x,y:1) for i in (2,3,4)]+[zero]
            X=[(i+1)*S[i] for i in (1,2,3,4)]
            Y=[(6-i)*S[i-1] for i in (1,2,3,4)]
            ans=[]
            for a,b in product(allv,repeat=2):
                if p==[a*x+b*y for x,y in zip(X,Y)]:ans.append((a,b))
            print(n,'axis',l,m,'fifth',p,'dxy',X,Y,'hit',ans)
if __name__=='__main__':test()
