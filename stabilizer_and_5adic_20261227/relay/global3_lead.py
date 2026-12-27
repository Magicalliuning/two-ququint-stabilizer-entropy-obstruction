from itertools import combinations,product
from collections import Counter
from pole3 import DIRECTIONS,ACT,STEP,POINTS,idx
def signs():
 us=[i for i in range(1,25) if STEP[i][0]>i]
 gs=[tuple(idx(a*i+b*j,c*i+d*j) for i,j in POINTS) for a,b,c,d in product(range(5),repeat=4) if (a*d-b*c)%5]
 ss={frozenset(h) for h in product(*[(i,STEP[i][0]) for i in us])}
 while ss:
  f=next(iter(ss))
  orb={frozenset(g[u] for u in f) for g in gs}
  ss-=orb
  yield tuple(sorted(min(tuple(sorted(o)) for o in orb))),len(orb)
def extensions(T):
 col={v:{i for i in range(25) if STEP[i][v] in T} for v in T}
 for n in range(1,13):
  for B in combinations(T,n):
   L=set.intersection(*(col[v] for v in B))-{0}
   for m in range(min(n-1,len(L))+1):
    for z in combinations(sorted(L),m):
     yield (0,)+z,B
if __name__=='__main__':
 q=list(signs());print(len(q),sum(k for _,k in q))
 ct=Counter();tot=0;ok=0
 for t,n in q:
  cnt=0
  for A,B in extensions(t):
   tot+=1;cnt+=1
   if len(A)*len(B)<10:continue
   f=Counter(STEP[i][j] for i in A for j in B)
   if any(k.isdisjoint(f) for k in DIRECTIONS):continue
   s=list(f.values()).count(1)
   if s>2:continue
   ok+=1
   k=(len(A),len(B),s,tuple(sorted(f.values())))
   if not ct[k] and len(ct)<20:print('shape',A,B,k)
   ct[k]+=1
  print('flag',n,t,cnt,ok,flush=True)
 print('end',tot,ok,len(ct),ct.most_common(15))
