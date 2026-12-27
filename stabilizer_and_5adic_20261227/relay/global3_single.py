from global3_lead import *
from collections import defaultdict
import json
from functools import lru_cache
def coeffs():
 return {tuple(map(int,x)) for x,n,d in json.load(open('local3.json'))['rows']}
def uniq(p):
 return [(u,tuple(i for i,j in enumerate(ACT[u]) if p[i] and p[j])) for u in range(1,25)]
def mov(L,unit,anchor):
 a,b=POINTS[unit];c,d=POINTS[L];y,x=POINTS[anchor]
 return tuple(idx(y+a*j+c*i,x+b*j+d*i) for i,j in POINTS)
def invert(g):
 return tuple(g.index(i) for i in range(25))
def lines(u):
 return {idx(a*j,b*j) for j in range(5) for a,b in (POINTS[u],)}
def ps():
 W=set()
 for p in coeffs():
  for u,G in uniq(p):
   if len(G)!=1:continue
   for v in set(range(25))-lines(u):
    W.add(tuple(p[i] for i in mov(v,u,G[0])))
 return sorted(W)
def bi(A,B):
 h=defaultdict(list)
 for i in A:
  for j in B:h[STEP[i][j]].append(i)
 return h
def normalize(A,B):
 h=bi(A,B)
 u=next(i for i,L in h.items() if len(L)==1)
 w=min(set(range(1,25))-lines(u))
 g=invert(mov(w,u,h[u][0]))
 return tuple(sorted(g[i] for i in A)),tuple(sorted(g[i] for i in B))
def flagfull():
 for t,n in signs():
  for A,B in extensions(t):
   if len(A)*len(B)<10:continue
   h=bi(A,B)
   if any(k.isdisjoint(h) for k in DIRECTIONS):continue
   if sum(len(L)==1 for L in h.values())>2:continue
   yield normalize(A,B)
def check(S,A,B,P):
 for u,L in S.items():
  if len(L)==1:
   if any(P[ACT[u][i]] for i in B):return 1
   if any(P[ACT[STEP[u][0]][i]] for i in A):return 1
   if P[L[0]]*P[ACT[u][L[0]]]%3!=2:return 1
   if any(i not in L and P[i] and P[ACT[u][i]] for i in range(25)):return 1
 for u,L in S.items():
  if len(L) not in (2,3):continue
  if not any(i not in L and P[i] and P[ACT[u][i]] for i in range(25)):continue
  if sum(P[i]*P[ACT[u][i]] for i in L)%3!=1:return 2
  coords={ACT[d][L[0]] for d in lines(STEP[L[0]][L[1]])}
  if not set(L)<=coords:return 3
  if any(P[i] and P[ACT[u][i]] for i in coords-set(L)):return 4
 return 0
if __name__=='__main__':
 opts=ps();p=coeffs()
 print('choices',len(opts),max(sum(len(L)==1 for u,L in uniq(r)) for r in p))
 S=list(flagfull());print('states',len(S),len(set(S)))
 ct=Counter()
 for A,B in S:
  h=bi(A,B)
  for t in opts:
   u=check(h,A,B,t);ct[u]+=1
   if not u and ct[u]<=5:print(A,B,t)
 print(ct)
