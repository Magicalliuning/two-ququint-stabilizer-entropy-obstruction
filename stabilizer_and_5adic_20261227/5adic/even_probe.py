from math import factorial,comb
from collections import defaultdict,Counter
import sys
import check_adic5 as C
def convert(t):
    x,y=C.ring(2,len(t))
    return x
def pr(p):
    return ' '.join(str(v)+''.join(c*j for c,j in zip('abcdef',k[2:])) for k,v in sorted(p.items())) or '0'
def exp(x):
    return sum([pow(factorial(i),-1,5)*x**i for i in range(5)],C.poly(0))
def source(m=0):
    vs=C.ring(2,6-2*int(bool(m)))
    X,Y,a,b,c,d=vs[:6]
    e,f=(1,m) if m else vs[-2:]
    return (1+X*Y)**3*exp(X*e)*exp(Y*f)*exp(a*X**3+b*X**2*Y+c*X*Y**2+d*Y**3)
def derivatives(A):
    Acoeff={(i,j):A.coeff(i,j) for i,j in {k[:2] for k in A}}
    def H(sign):
        p=defaultdict(C.Poly)
        for (i,j),v in Acoeff.items():
            for x in range(i+1):
                for y in range(j+1):
                    p[x,y,i-x,j-y]=v*(comb(i,x)*comb(j,y)*sign**(x+y))
        return p
    G=defaultdict(C.Poly)
    for (x,y,r,s),p in H(1).items():
        for (i,j,a,b),q in H(-1).items():
            if x+i<=4 and y+j<=4 and (x+i+y+j)%2==0 and r+a<=4 and s+b<=4:
                k=(4-x-i,4-y-j,r+a,s+b)
                G[k]=G[k]+p*q
    Q={k:v*pow(factorial(k[0])*factorial(k[1]),-1,5) for k,v in G.items() if v}
    return Q
def product(Q):
    z=defaultdict(C.Poly)
    for (i,j,r,s),p in Q.items():
        for (k,l,a,b),q in Q.items():
            if i+k<=4 and j+l<=4 and r+a<=4 and s+b<=4 and (r+s+a+b)%2==0:
                ix=i+k,j+l,r+a,s+b
                z[ix]=z[ix]+(p*q)*((-1)**(a+b))
    return {k:v for k,v in z.items() if v}
if __name__=='__main__':
    m=int(sys.argv[1]) if len(sys.argv)>1 else 0
    Q=derivatives(source(m))
    for k in sorted(Q,key=lambda k:(sum(k),k)):
        if sum(k)<=4:print(''.join(map(str,k)),pr(Q[k]))
    if m:
        R=product(Q)
        for k in sorted(R,key=lambda k:(len(R[k]),k))[:30]:print('r',''.join(map(str,k)),pr(R[k])[:140])
        print('total',len(R),'degrees',Counter(max(map(sum,t)) for t in R.values()))

