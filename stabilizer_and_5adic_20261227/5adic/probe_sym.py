import sympy as s
from itertools import product
x,y,u,v=s.symbols("x y u v")
def trunc(h):
    z=s.Poly(h,x,y,u,v,modulus=5)
    return sum(t*x**a*y**b*u**c*v**d for (a,b,c,d),t in z.terms() if a<5 and b<5)
def ext(h,i,j):return s.Poly(trunc(h),x,y).coeff_monomial(x**i*y**j)
def exceptional():
    P=1+u*x+v*y+x*y;H=x**4*y**4
    for q in [7,6,5,4]:
        r=0
        for a in range(q-4,5):
            b=q-a
            if a>0 and b<4:
                r-=x**a*y**b*ext(P*s.diff(H,x),a,b+1)*pow(a,-1,5)
            elif b>0 and a<4:
                r-=x**a*y**b*ext(P*s.diff(H,y),a+1,b)*pow(b,-1,5)
            else:raise ValueError
        H=trunc(H+r)
    m=[trunc(P*s.diff(H,t)) for t in (x,y)]
    assert all(s.Poly(l,x,y).total_degree()<=4 for l in m)
    return H,m
if __name__=='__main__':
    H,(m,n)=exceptional()
    print(H,m,n,sep='\n')
    for a,b in ((m,x),(m,y),(n,y)):
        print(ext(a*s.diff(H,b),4,4))
    print('uv=1')
    for l in (H,m,n):
        print(s.Poly(l.subs({u:1,v:1}),x,y,modulus=5).as_expr())
