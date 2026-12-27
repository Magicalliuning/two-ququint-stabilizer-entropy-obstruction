from itertools import product,combinations
from math import gcd
def reduce(t):
    return tuple(t[i]-t[4] for i in range(4))
def w(j):return reduce([int(i==j%5) for i in range(5)])
Z=(0,)*4;O=w(0)
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def neg(x):return tuple(-b for b in x)
def sub(x,y):return add(x,neg(y))
def mul(x,y):
    t=[0]*5
    for i,a in enumerate(x):
        for j,b in enumerate(y):t[(i+j)%5]+=a*b
    return reduce(t)
def con(x,t):
    z=Z
    for i,a in enumerate(x):z=add(z,tuple(a*j for j in w(i*t)))
    return z
def norm(x):
    q=O
    for j in range(1,5):q=mul(q,con(x,j))
    assert q[1:]==Z[1:]
    return q[0]
def choices(j):
    if j:return [neg(add(w(2*j),w(4*j)))]
    return [neg(add(w(k),w(-k))) for k in (1,2)]
def records():
    for u,v in product(range(5),repeat=2):
        a=w(3*(u+v)); b=w(-3*(u+v))
        f=mul(w(u),b);g=mul(w(v),b)
        assert mul(f,g)==O
        for s,t in product(choices(u),choices(v)):
            yield u,v,[a,b,mul(b,s),mul(b,t),None,f,g,mul(a,sub(O,t)),mul(a,sub(O,s))]
def equations(P,C):
    out={}
    for i,j in combinations(range(len(P)),2):
        u,v=tuple((r-s)%5 for r,s in zip(P[i],P[j]))
        k=min((u,v),(-u%5,-v%5))
        l,b=out.get(k,(Z,neg(O)))
        if C[i] is None:l=add(l,C[j])
        elif C[j] is None:l=add(l,C[i])
        else:b=add(b,mul(C[i],C[j]))
        out[k]=(l,b)
    t=neg(add(O,O))
    for z in C:
        if z is not None:t=add(t,mul(z,z))
    return out,t
def solve(C):
    coords=[(0,0),(1,0),(2,1),(2,4),(3,0),(3,2),(3,3),(4,1),(4,4)]
    out,t=equations(coords,C)
    vals=[]
    for l,b in out.values():
        if l==Z:
            if b!=Z:vals.append(b)
            continue
        vals.append(add(mul(b,b),mul(mul(l,l),t)))
    for (l,b),(g,h) in combinations(out.values(),2):
        z=sub(mul(l,h),mul(b,g))
        if z!=Z:vals.append(z)
    return gcd(*(norm(x) for x in vals)),[(k,l,b) for k,(l,b) in out.items() if l==Z and b!=Z]
if __name__=='__main__':
    for u,v,C in records():
        d,arr=solve(C);print(u,v,d,arr)
