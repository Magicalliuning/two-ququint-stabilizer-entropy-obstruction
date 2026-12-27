from collections import Counter
from itertools import product
from local_line_probe import make
def traces():
    plus,mul,hset,twin,w,inv=make(11)
    return sorted({min(tuple(v[(j+k*i)%5] for i in range(5)) for k in range(1,5) for j in range(5)) for a,b in product(hset,repeat=2) for v in [inv([1,a,b,twin[b],twin[a]])]})
def levels(t,d):
    L={}
    for r in product(range(5),repeat=5):
        m=max(r)+1
        if len(set(r))!=m or m==1:continue
        n=tuple(sum(t[i]*t[(i+d)%5]*4 for i in range(5) if r[i]==a)%11 for a in range(m))
        if n[0] and n[-1] and sum(n)==5:
            L[r]=n
    return L
def order(t):
    return tuple(sorted(set(t)).index(v) for v in t)
def ranks(a,d):
    return order(tuple(a[i]-a[(i+d)%5] for i in range(5)))
def reachable(bound):
    S={}
    for v in product(range(-bound,bound+1),repeat=4):
        a=(0,)+v
        if len(set(a))==1:continue
        S.setdefault((ranks(a,1),ranks(a,2)),a)
    return S
if __name__=='__main__':
    S=reachable(6)
    print('reachable',len(S))
    for t in traces():
        l,r=levels(t,1),levels(t,2)
        hits=[(v,x,y,l[x],r[y]) for (x,y),v in S.items() if x in l and y in r]
        print(t,len(l),len(r),len(hits),hits[:4],flush=True)
