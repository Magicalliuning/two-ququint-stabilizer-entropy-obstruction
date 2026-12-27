from global3_single import *
from itertools import combinations,product
from functools import lru_cache
from collections import Counter
from time import monotonic
I=range(5)
def split(p):return tuple(p[5*i:5*i+5] for i in I)
def pairs(R,d):
 return tuple((i,s) for i,r in enumerate(R) for s in I if r[s]*r[(s+d)%5])
def line(d):
 return tuple((i,(s+d)%5) for i in I for s in I)
def scales(r):
 return {tuple(tuple(row[s*k%5] for s in I)for row in r) for k in (1,2,3,4)}
def polerows():
 for s in I:
  for a,b in [((s,),((s+1)%5,)),((s,),((s+2)%5,)),((s,),((s+1)%5,(s+2)%5)),((s,(s-1)%5),((s+1)%5,))]:
   yield a,b
def prof(p):
 return {i for i,r in enumerate(p) if r}
@lru_cache(None)
def opts(p):
 v=prof(p)
 return [(a,b) for a,b in polerows() if v.issubset(a+b)]
def lift(R,T,d):
 f=[(i,s) for i,(a,b) in T.items() for s in a if (s+d)%5 in b]
 if not f:return 'absent'
 q=pairs(R,d)
 if all(a in f for a in q):return 'full'
 if len(f)==1:return None
 if sum(R[i][s]*R[i][(s+d)%5] for i,s in f)%3!=1:return None
 (i,s),(j,t)=f[:2]
 u=(t-s)*pow(j-i,-1,5)%5
 c=(s-u*i)%5
 if any((x-u*r-c)%5 for r,x in f):return None
 if any((i,s) not in f and (s-u*i-c)%5==0 for i,s in q):return None
 return (u,c)
def ranges(T,d):
 return {(i,s) for i,(a,b) in T.items() for s in I if s in b or (s+d)%5 in a}
def delta(R,T,d,L):
 if type(L)!=tuple:return [None]
 u,c=L
 # g_t(s) at each row i can only use positions in ranges(T,d) for pole rows
 h=ranges(T,d)
 V={j for j in I if j!=c and all((i,(j+u*i)%5) in h for i in T)}
 q={(s-u*i)%5 for i,s in pairs(R,d) if i not in T}
 if not q.issubset(V):return []
 opts=[]
 for U in product((0,1),repeat=len(V-q)):
  G=q|{j for j,k in zip(sorted(V-q),U) if k}
  if not G:continue
  if any((s-u*i)%5 in G and (s-d-u*i)%5 in G and not R[i][s] for i in I if i not in T for s in I):continue
  opts.append(G)
 return opts
def rough(R):
 pr=[i for i,r in enumerate(R) if opts(r)]
 for h in (1,2,3):
  for t in combinations(pr,h):
   for L in product(*(opts(R[i]) for i in t)):
    T=dict(zip(t,L))
    a=lift(R,T,1)
    if not a:continue
    b=lift(R,T,2)
    if not b:continue
    yield T,a,b
if __name__=='__main__':
 t=monotonic();ct=Counter();d=Counter();e=Counter()
 for p in sorted(coeffs()):
  S=split(p)
  k=[(u,L) for u,L in uniq(p) if len(L)==1]
  if k:print('unique',p,k)
  for R in scales(S):
   for T,a,b in rough(R):
    j=(len(T),str(a) if type(a)!=tuple else 'line',str(b) if type(b)!=tuple else 'line')
    ct[j]+=1
    X=delta(R,T,1,a);Y=delta(R,T,2,b)
    if not X or not Y:continue
    d[j]+=1
    e[j]+=len(X)*len(Y)
 print('cost',monotonic()-t,'sum',sum(ct.values()),sum(d.values()),sum(e.values()))
 print(ct,d,e)
