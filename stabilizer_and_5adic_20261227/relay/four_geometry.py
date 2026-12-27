from one_empty_geometry import *
def classes(I,d):
    edges=[(i,(i+d)%5) for i in I if (i+d)%5 in I]
    for x in product(range(len(edges)),repeat=len(edges)):
        m=max(x)+1
        if len(set(x))!=m:continue
        for n in gaps(x) if m>1 else [(5,)]:
            yield tuple((tuple(a for (a,b),r in zip(edges,x) if j==r),v) for j,v in enumerate(n))
def sortedclasses(I,d):
    return sorted({tuple(sorted(k)) for k in classes(I,d) if all(v for u,v in k)})
def allfour():
    I=(1,2,3,4)
    a=sortedclasses(I,1)
    b=sortedclasses(I,2)
    for e,f in product(a,b):
        if min(len(e),len(f))==1:continue
        for sizes in product(range(1,5),repeat=4):
            s=(0,)+sizes
            L=(e,f)
            if all(all(s[i]+s[(i+d)%5]<=n+1 for i in h) and sum(s[i]*s[(i+d)%5] for i in h)>=n for d,z in enumerate(L,1) for h,n in z):
                if max(s)<=2 and len([k for k in s if k==2])<=1:continue
                yield (s,L)
def distinct_conf():
    # x1..4,y1..4. Bounds on support sizes in the two incompatible bases.
    I=(1,2,3,4)
    A,B=[[l for l in classes(I,d) if len(l)>1] for d in (1,2)]
    def pairs(l,d):
        C=[];lo=0
        for ii,m in l:
            for i in ii:
                j=(i+d)%5
                if lo+m<5:C.append((2*i,2*j+1,lo+m+1))
                if lo>0:C.append((2*i+1,2*j,6-lo))
            lo+=m
        return C
    def feasible(l,r):
        # Positive x_j,y_j. size1 + size2 >=6.
        C=pairs(l,1);D=pairs(r,2)
        a,b=[1]*10,[5]*10
        for t in range(45):
            for u,v,n in C:b[u]=min(b[u],n-a[v]);b[v]=min(b[v],n-a[u])
            for u,v,n in D:a[u]=max(a[u],12-n-b[v]);a[v]=max(a[v],12-n-b[u])
            if any(i>j for i,j in zip(a,b)):return False
        return True
    return [(l,r) for l,r in product(A,B) if feasible(l,r)]
if __name__=='__main__':
    dist=distinct_conf()
    print('distinct',len(dist),dist[:3])
    g=Counter(canonical(p) for p in allfour())
    print('total',len(g),sum(g.values()))
    for p,n in g.items():
        res=list(configurations(p))
        if res:print(n,p,len(res),res[:1])
