import itertools as it
from collections import Counter,defaultdict
from time import monotonic
r=range(5); F=range(3)
vs=[(1,0)]+[(a,1) for a in r]  # i row first
g=[0,2,1,1,2]
def diags():
    v=[[[s*g[(a*i+b*x-j)%5] for i in r for x in r] for s,j in it.product((1,-1),r)] for a,b in vs]
    for u in it.product((0,5),(0,5),range(10),range(10),range(10),range(10)):
        yield bytes((1+sum(t))%3 for t in zip(*(v[i][j] for i,j in enumerate(u))))
def orbits(full=False):
    gens=[(1,0,0,1,1,0),(1,0,0,1,0,1),(2,0,0,1,0,0),(1,0,0,2,0,0),(1,0,1,1,0,0)]
    if full:gens.append((0,1,1,0,0,0))
    maps=[tuple(((a*i+b*x+u)%5)*5+(c*i+d*x+v)%5 for i in r for x in r) for a,b,c,d,u,v in gens]
    src=set(diags());print('normalized',len(src),flush=True)
    orbs={}
    while src:
        z=next(iter(src))
        seen={z};todo=[z]
        while todo:
            q=todo.pop()
            for m in maps:
                h=bytes(map(q.__getitem__,m))
                if h not in seen:
                    seen.add(h);todo.append(h)
        src-=seen
        orbs[min(seen)]=len(seen)
    print(len(orbs),sum(orbs.values()),Counter(orbs.values()),flush=True)
    return orbs
def planes():
    a=[t for t in it.product(F,repeat=5) if sum(t)%3 and len(set(t))>1]
    twins=[]
    for x in a:
        for y in a:
            if sum(u*v for u,v in zip(x,y))%3==2 and all(not sum(u*v for u,v in zip(x,y[i:]+y[:i]))%3 for i in range(1,5)):
                twins.append([u+3*v for u,v in zip(x,y)])
    print('twins',len(twins))
    return [tuple(x+9*y for x,y in zip(u,v)) for u,v in it.product(twins,repeat=2)]
def catalogs():
    X=[(0,)*i+(1,)+z for i in r for z in it.product(F,repeat=4-i)]
    D=defaultdict(Counter)
    D[bytes(5)][0]+=1
    for x,y in it.product(X,list(it.product(F,repeat=5))[1:]):
        p=bytes(a*b%3 for a,b in zip(x,y))
        z=[sum(x[i]*y[(i+d)%5] for i in r)%3 for d in (1,-1,2,-2)]
        D[p][z[0]+3*z[1]+9*z[2]+27*z[3]]+=1
    return D
def test():
    D=catalogs();print('catalog',Counter(len(x) for x in D.values()))
    opts=planes()
    masks=[[0]*81 for i in r]
    for k,p in enumerate(opts):
        for i,c in enumerate(p):masks[i][c]|=1<<k
    O=orbits()
    ct=Counter(); start=monotonic()
    for P,n in O.items():
        R=[D[P[i:i+5]] for i in range(0,25,5)]
        q=(1<<len(opts))-1
        for i,d in enumerate(R):
            q&=sum(masks[i][c] for c in d)
        j=q.bit_count()
        k=0
        while q:
            bit=q&-q;q-=bit
            z=opts[bit.bit_length()-1]
            a,b,c,d,e=[t[l] for t,l in zip(R,z)]
            k+=a*b*c*d*e
        ct[P]=j,k
    print('elapsed',monotonic()-start,'total',sum(n for n,k in ct.values()),sum(k for n,k in ct.values()),flush=True)
    print('largest',sorted(ct.values(),key=lambda t:-t[1])[:20])
    print('population',Counter(len(str(n)) for _,n in ct.values()))
if __name__=='__main__':test()
