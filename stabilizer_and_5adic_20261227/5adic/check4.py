"""Independent integer, real-factor SOS check of order-4 sectors."""
from collections import defaultdict,Counter
from itertools import combinations_with_replacement,product
from math import factorial,prod
from fractions import Fraction as Q
import gzip,json,sys
if not __debug__:raise RuntimeError('assertions required')
V=list(product(range(5),repeat=2))
def add(x,u,s):
    return tuple((a+s*b)%5 for a,b in zip(x,u))
def mon(x,y):
    return tuple(sorted(x+y))
def rules(h,k):
    seen=set();coord={};w=[]
    for p in V:
        if p in seen:continue
        t=p;orb=[]
        while t not in seen:
            seen.add(t);orb.append(t)
            t=(2*t[0]%5,(2 if h==0 else -1)*t[1]%5)
        assert t==p
        if k and len(orb)%2:continue
        for i,x in enumerate(orb):
            coord[x]=len(w),(-1)**(i*k)
        w.append(len(orb))
    return coord,w
def weights(w,d):
    return {a:prod(w[i] for i in a)*factorial(d)//prod(factorial(v) for v in Counter(a).values()) for a in combinations_with_replacement(range(len(w)),d)}
def purity(coord,w,t):
    B=defaultdict(Counter)
    for x in V:
        for u in V:
            a=add(x,u,1);b=add(x,u,-1)
            if a in coord and b in coord:
                (i,c),(j,d)=coord[a],coord[b]
                B[u][x]=(tuple(sorted((i,j))),c*d)
    P=Counter()
    for u,v in product(V,repeat=2):
        H=Counter()
        for x in B[u].keys() & B[v].keys():
            i,c=B[u][x];j,d=B[v][x]
            H[i,j]+=c*d
        for (i,j),a in H.items():
            for (k,l),b in H.items():
                P[mon(i,l),mon(j,k)]+=a*b
    if t==4:return P
    R=Counter()
    for x,b in weights(w,t-4).items():
        for (i,j),a in P.items():
            R[mon(i,x),mon(j,x)]+=a*b
    return R
def gram(rows,n,t):
    P=Counter();r=0
    for b in rows:
        L=len(b[0][0]);M=len(b[0][2]);assert M>0
        r+=M;T=[]
        for x,y,a in b:
            assert len(x)==L and len(y)==t-L and len(a)==M
            assert all(type(i) is int and i<n and i>=0 for i in x+y)
            assert all(type(j) is int for j in a)
            T.append((tuple(x),tuple(y),a))
        for h,(x,y,a) in enumerate(T):
            for j in range(h,len(T)):
                u,v,g=T[j]
                X,Y=mon(x,v),mon(y,u)
                w=sum(i*k for i,k in zip(a,g))
                P[X,Y]+=w
                if h!=j:P[Y,X]+=w
    return P,r
def verify(tag):
    with gzip.open('order4_'+tag+'.json.gz','rt') as f:
        o=json.load(f)
    h,k,t,D,n,L=(o[x] for x in ('kind','k','t','D','n','L'))
    assert all(type(i) is int for i in (h,k,t,D,n,L))
    assert (h,k)==tuple(map(int,tag[:2])) and t>=4 and D==2**38
    U,w=rules(h,k)
    assert len(w)==n==[7,6,8,7][2*h+k]
    W=weights(w,t);P=purity(U,w,t)
    A,r=gram(o['squares'],n,t)
    def error(add):
        V=Counter()
        for x,y in P.keys()|A.keys()|{(i,i) for i in W}:
            a=(P[x,y]*D**2-A[x,y])*10**6
            if x==y:
                a-=(L+add)*D**2*W[x]
            V[W[x]*W[y]]+=a*a
        return sum(Q(s,m*(D**2*10**6)**2) for m,s in V.items())
    E=error(0);delta=Q(L,10**6)-Q(49,625)
    assert delta>0 and E<delta**2
    q=next(a for a in [1,2,5,10,25,50,100,200,300,400,500,600] if E<Q(a,10**6)**2)
    assert Q(q,10**6)<=delta
    print('sector',tag,'n',n,'t',t,'squares',r,'squared error',E,'strict P >',Q(L-q,10**6),flush=True)
    if '--tamper' in sys.argv:
        assert error(1000)>delta**2
        i=(0,)*t
        A[i,i]+=10**5*D**2
        assert error(0)>delta**2
        print('REJECT raised target and added square')
    return E
if __name__=='__main__':
    for x in [s for s in sys.argv[1:] if s!='--tamper'] or ['00','01','10','11']:
        verify(x)
    print('order4 polynomial checks PASS')
