from itertools import product,combinations
import numpy as np
V=[(x,y) for x,y in product(range(5),repeat=2) if (x,y)<=(-x%5,-y%5)]
def rep(x,y):return min((x%5,y%5),(-x%5,-y%5))
group={tuple(V.index(rep(a*x+b*y,c*x+d*y)) for x,y in V) for a,b,c,d in product(range(5),repeat=4) if (a*d-b*c)%5}
def cases():
    seen=set()
    for h in (5,10):
        for s in combinations(range(1,13),h):
            if s in seen:continue
            orb={tuple(sorted(g[j] for j in s)) for g in group};seen.update(orb)
            a,b,c=[sum(f(*V[j]) for j in s)%5 for f in (lambda x,y:x*x,lambda x,y:x*y,lambda x,y:y*y)]
            D=(a*c-b*b)%5
            if D:yield s,D,len(orb)
def sign(s):
    return np.array([int(j not in s)*2-1 for j in range(13)])
def polys(m):return np.array([[x**a*y**(k-a)%5 for x,y in V] for k in range(0,m+1,2) for a in range(k+1)])
W=polys(2)*np.array([1]+[2]*12)
def explore(s):
    f=sign(s)
    out=[]
    for m in product(range(5),repeat=4):
        if not any(m):continue
        a=np.array(m)@polys(2)%5
        k=a*f%5
        if not np.isin(k,[0,1,4]).all():continue
        n=np.count_nonzero(k)
        H=np.array(list(product([1,-1],repeat=n-1)))
        x=np.zeros((len(H),13),int);ix=np.flatnonzero(k)
        x[:,ix[0]]=1;x[:,ix[1:]]=H
        x*=np.where(k==4,2,1)
        x=x[np.all(x@W.T%5==0,axis=1)]
        if len(x):out.append((m,len(x),x[0]))
    return out
if __name__=='__main__':
    for s,D,l in cases():
        out=explore(s)
        print(s,D,l,'solutions',sum(j for m,j,x in out),out[:1])

