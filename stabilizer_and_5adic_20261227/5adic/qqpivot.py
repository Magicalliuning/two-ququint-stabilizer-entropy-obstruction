from collections import defaultdict
from math import factorial
from itertools import product
import sympy as s
a,b,c,d,e=s.symbols('a b c d e')
def test(j,form=1,leading=2):
    R=sum(v*s.Symbol('x')**i for i,v in enumerate([a,b,c,d,e]) if i+j>=2 and not (j==2 and i==0))
    x=s.Symbol('x')
    q={}
    for i,k,l,m in product(range(5),repeat=4):
        if k+l*j+m*leading!=4:continue
        v=s.expand((1+form*x)*R**l).coeff(x,4-i)
        if v:q[i,k,l,m]=v*pow(factorial(i)*factorial(k)*factorial(l)*factorial(m),-1,5)
    r=defaultdict(int)
    for t,u in product(q,repeat=2):
        key=tuple(x+y for x,y in zip(t,u))
        if max(key)<5:r[key]+=q[t]*q[u]*(-1)**sum(t)
    F={}
    for k,v in sorted(r.items(),key=lambda r:(r[0][2],r[0][0])):
        v=s.Poly(v,a,b,c,d,e,modulus=5).as_expr()
        if v and v not in F.values():F[k]=v
    return F
if __name__=='__main__':
    for j in range(1,5):
        print('j=',j)
        for k,v in test(j).items():print(k,v)
