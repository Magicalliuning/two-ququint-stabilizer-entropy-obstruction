from itertools import product
from collections import defaultdict,Counter
p=11
W=[pow(3,i,p) for i in range(5)]
I=range(5)
labels=[(0,1),(0,2)]+[(u,v) for u in (1,2) for v in I]
def normalize(v):
    a=pow(next(i for i in v if i),-1,p)
    return tuple(x*a%p for x in v)
def orbit_reps():
    pool=set((0,)*t+(1,)+tail for t in I for tail in product(range(p),repeat=4-t))
    while pool:
        x=min(pool)
        pool.remove(x)
        todo=[x];k=0
        while todo:
            y=todo.pop()
            k+=1
            for z in (y[-1:]+y[:-1],
                      tuple(a*b%p for a,b in zip(y,W)),
                      tuple(a*W[j*j%5]%p for j,a in enumerate(y)),
                      tuple(sum(W[i*j%5]*a for j,a in enumerate(y))%p for i in I)):
                z=normalize(z)
                if z in pool:
                    todo.append(z);pool.remove(z)
        yield x,k

def vector(x,u,v):
    return tuple(x[(j-u)%5]*W[(v*(j-3*u))%5]%11 for j in I)
def compatible(x,t):
    j=x.index(1)
    pairs=[(vector(x,u,v),vector(x,-u,-v)) for u,v in labels]
    prof=defaultdict(list)
    for tail in product(range(p),repeat=4):
        y=list(tail)
        y.insert(j,0)
        y[j]=(t-sum(i*r for i,r in zip(x,y)))%11
        a,b,c,d,e=y
        out=[]
        for (l,m,n,o,s),(L,M,N,O,S) in pairs:
            U=(l*a+m*b+n*c+o*d+s*e)%11
            V=(L*a+M*b+N*c+O*d+S*e)%11
            if not U and not V:
                out.append(0)
            elif U*V%11 in (1,3,5,9):
                out.append(U*V%11)
            else:
                break
        else:
            prof[tuple(out)].append(y)
    return prof
if __name__=='__main__':
    reps=list(orbit_reps())
    print('orbits',len(reps),reps,flush=True)
    for t in [3,4,6,10]:
        z=0;cnt=Counter()
        for x,k in reps:
            ok=compatible(x,t)
            if ok:
                b=sum(len(f) for f in ok.values())
                z+=b*k
                print(t,x,k,len(ok),b,list(ok.keys())[:1])
                for v,f in ok.items():
                    cnt[tuple(sorted(v))]+=len(f)*k
        print('total',t,z,len(cnt),cnt.most_common(10),flush=True)
