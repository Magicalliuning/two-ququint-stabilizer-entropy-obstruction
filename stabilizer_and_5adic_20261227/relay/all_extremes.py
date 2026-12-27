from global3_single import *
from collections import Counter
def states():
 rules=Counter()
 for t,n in signs():
  for A,B in extensions(t):
   h=bi(A,B)
   m=sum(len(L)==1 for L in h.values())
   if m>=3:continue
   yield A,B,h,m
def integralrows(A,B):
 out=[]
 for l in DIRECTIONS:
  if l.isdisjoint(side0(A,B)):
   full=0
   used=0
   for i in range(25):
    e={ACT[u][i] for u in l}|{i}
    if min(e)!=i:continue
    if e.issubset(A) or e.issubset(B):full+=1
    if not e.isdisjoint(A+B):used+=1
   out.append((full,used))
 return out
def side0(A,B):return {STEP[i][j] for i in A for j in B}
if __name__=='__main__':
 W=ps()
 ct=Counter();z=Counter();q=Counter();ex={};cnt=Counter()
 for A,B,h,m in states():
  ct[m]+=1
  if m:
   a,b=normalize(A,B);H=bi(a,b)
   V=[p for p in W if not check(H,a,b,p)]
   if not V:continue
   cnt[m]+=len(V)
  L=integralrows(A,B)
  pos=(m,len(A),len(B))
  z[pos]+=1
  ex[pos]=A,B,h
  q[(m,tuple(L))]+=1
 print('initial',ct,'with target',cnt,'sizes',len(z),z.most_common(40),flush=True)
 print('classes',len(q),q.most_common(45))
 for k,(A,B,H) in sorted(ex.items()):
  if k[0] or max(L[0] for L in integralrows(A,B))<1:print('ex',k,A,B,sorted(map(len,H.values())))
