from shape_geometry import *
def orders():
    return [x for x in product(range(5),repeat=5) if max(x)>0 and len(set(x))==max(x)+1]
def gaps(z):
    n=max(z)+1
    return [((a,)+middle+(5-a-sum(middle),)) for a in range(1,5) for middle in product(range(4),repeat=n-2) if sum(middle)<5-a]
def reduced_options(rank,d):
    # Assumes diagonal arrays P nonempty on rows 1..4
    used={rank[i] for i in range(1,5) if (i+d)%5}
    return [n for n in gaps(rank) if {j for j,u in enumerate(n) if u}==used]
def constraints(J,x,y,l,r):
    upper=[4 if i in J else 0 for i in range(5)]
    constr=[]
    for d,z,w in [(1,x,l),(2,y,r)]:
        for i in J:
            j=(i+d)%5
            if j not in J:continue
            bound=w[z[i]]
            upper[i]=min(upper[i],bound);upper[j]=min(upper[j],bound)
            constr.append((i,j,bound+1))
    for s in product(*(range(1,i+1) if i else (0,) for i in upper)):
        if all(s[a]+s[b]<=h for a,b,h in constr):yield s
def conflict0(size,x,y,l,r):
    ks=[i for i in range(5) if size[i]==2]
    if max(size)>2:return False
    if len(ks)<=1:return True
    if len(ks)>2:return False
    for d,z,w in [(1,x,l),(2,y,r)]:
        for j,n in enumerate(w):
            if n!=2:continue
            forced={e for i in range(5) if z[i]==j and size[i] and size[(i+d)%5] for e in [i,(i+d)%5]}
            if set(ks)<=forced:return True
    return False
def simple(p):
    s,L=p
    return (s,tuple(tuple(sorted((tuple(i for i in edges if s[i] and s[(i+d)%5]),n) for edges,n in layer if n)) for d,layer in enumerate(L,1)))
def classify():
    rank=orders()
    first={j:reduced_options(j,1) for j in rank}
    second={j:reduced_options(j,2) for j in rank}
    bas={j:gaps(j) for j in rank}
    mono=0;cnt=0;badconf=0;bad=[]
    A=Counter()
    for x,y in product(rank,repeat=2):
        if not partial(x,y):continue
        mono+=1
        for l,r in product(bas[x],bas[y]):
            if not conf(x,y,l,r):
                badconf+=1
                if len(bad)<4:bad.append((x,y,l,r))
        for l,r in product(first[x],second[y]):
            z=x,y,l,r
            cnt+=1
            for s in constraints((1,2,3,4),*z):
                if not conflict0(s,*z):A[canonical(simple(pattern(z,s)))]+=1
    print(mono,cnt,badconf,bad,len(A),sum(A.values()),flush=True)
    return A
if __name__=='__main__':
    g=classify()
    print(Counter((sum(s),max(s)) for s,_ in g))
    for p,n in g.items():
        res=list(configurations(p))
        if res:print(n,p,len(res),res[:1])
