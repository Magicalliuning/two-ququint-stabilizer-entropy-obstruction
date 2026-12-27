from descent3 import *
from global3_single import ps,bi,check as test,lines
from collections import Counter
from global3_lead import signs
def remains():
 opts=ps()
 for t,n in signs():
  for A,B in extensions(t):
   h=terms(A,B)
   s=sum(len(L)==1 for L in h.values())
   if s not in (1,2):continue
   a,b=normalize(A,B,h)
   h=terms(a,b)
   unique=[(u,L[0]) for u,L in h.items() if len(L)==1]
   p=[p for p in opts if not reason(a,b,unique,p)]
   if p:yield a,b,h,p
def describe(p):return ' '.join(''.join(map(str,p[i:i+5])) for i in range(0,25,5))
def seqs(p,A=(0,),B=(1,)):
 # next lowest level as candidates transfers
 for d in NONZERO:
  if d==1:continue
  ll=(STEP[d][1],)
  t=ACT[d]
  P={i for i,j in enumerate(t) if p[i] and p[j]}
  for E in ((0,),ll,(0,)+ll):
   if len(set(E))!=len(E) or any(x==1 or t[x]==0 for x in E):continue
   if len(E)==1:
    if set(E)==P:yield d,E,'full'
   else:
    if P<=set(E):yield d,E,'full';continue
    if sum(p[i]*p[t[i]] for i in E)%3!=1:continue
    U=lines(ll[0])
    if not (U-set(E))&P:yield d,E,'line'
if __name__=='__main__':
 c=Counter();m=Counter();k=Counter();examples={}
 for a,b,h,Q in remains():
  i=(len(a),len(b))
  c[i]+=1;k[i]+=len(Q)
  for p in Q:
   m[(i,test(h,a,b,p))]+=1
   examples[i]=a,b,describe(p)
 print(c,k,m,examples,flush=True)
 s=set();c=Counter()
 for p in ps():
  S=list(seqs(p));c[len(S)]+=1
  if len(S) not in s:
   s.add(len(S));print(describe(p),S)
 print(c)
