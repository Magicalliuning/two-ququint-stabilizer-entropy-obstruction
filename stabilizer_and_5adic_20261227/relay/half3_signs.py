from half3_support import *
from local3 import MUL,W,ROOTS,TWIN,ADD,total
from collections import defaultdict,Counter
import math,pickle
def signs(C,r,reg):
 a,b,x,y=C
 positions=sorted(a)+sorted(b)+sorted(x)+sorted(y)
 def v(h,k):
  t=[0]*5
  for i in sorted(k):
   t[i]=next(h)
  return t
 n=sum(map(len,C))
 for q in product((1,2),repeat=max(0,n-1)):
  it=iter((1,)+q)
  A,B,U,V=(v(it,i) for i in C)
  diag=tuple((A[i]*B[i] if reg else A[i]*V[i]+U[i]*B[i])%3 for i in I)
  if diag!=r:continue
  yield A,B,U,V
def seq(Q,d,reg):
 A,B,U,V=Q
 def value(i,j):return (A[i]*B[j] if reg else A[i]*V[j]+U[i]*B[j])%3
 f=tuple(value(i,(i+d)%5) for i in I)
 g=tuple(value((i+d)%5,i) for i in I)
 return f,g
def val(F):return total(MUL[a][W[i]] for i,a in enumerate(F))
def pure_pairs():
 for f,g in product(list(product(range(3),repeat=5)),repeat=2):
  if all(sum(f[i]*g[(i+d)%5] for i in I)%3==2*(d==0) for d in I):yield f,g
allowed=list(pure_pairs())
def trans_rows(z,t):
 return total(ROOTS[t*i%5][a] for i,a in enumerate(z))
def test(P,ct):
 n=0
 for f,g in allowed:
  opts=[P[i].get((f[i],g[i])) for i in I]
  if not all(opts):continue
  ct[0]+=1
  n+=math.prod(map(len,opts))
  for A,B,C,D,E in product(*opts):
   a=ADD[ADD[ADD[A[0]][B[0]]][ADD[C[0]][D[0]]]][E[0]]
   b=ADD[ADD[ADD[A[1]][B[1]]][ADD[C[1]][D[1]]]][E[1]]
   if TWIN[a]!=b:continue
   ct[2]+=1
   x,y=zip(A,B,C,D,E)
   for t in range(1,5):
    if TWIN[trans_rows(x,t)]!=trans_rows(y,t):break
    ct[2+t]+=1
 ct[1]+=n
def absent(R,T,a,b,U,V,L):
 d=1 if a=='absent' else 2
 P=[]
 for i in I:
  H=defaultdict(set)
  for C in L[i]:
   for sign in signs(C,R[i],i not in T):
    f,g=seq(sign,d,i not in T)
    H[sum(f)%3,sum(g)%3].add((val(f),val(g)))
  P.append(H)
 ct=[0]*7
 test(P,ct)
 return ct
def both(R,T,a,b,U,V,L):
 P=[]
 for i in I:
  H=set()
  for C in L[i]:
   for sign in signs(C,R[i],i not in T):
    f,g=seq(sign,1,i not in T)
    j=(a[0]*i+a[1])%5
    H.add((f[j:]+f[:j],g[j:]+g[:j]))
  P.append(H)
 ct=[0,0,0]
 for tbl in product(*P):
  ct[0]+=1
  G=tbl[0][1]
  if any(k!=G for t,k in tbl):continue
  ct[1]+=1
  k=next(i for i in I if G[i])
  if all((sum(row[0][j] for row in tbl)*G[k])%3==int(j==k) for j in range(1,5)):
   ct[2]+=1
 return ct
if __name__=='__main__':
 S=list(survivors())
 with open('half3_states.tmp','wb') as f:pickle.dump(S,f)
 print('s',len(S))
 for i,q in enumerate(S):
  k=absent(*q) if 'absent' in q[2:4] else both(*q)
  print(i,k,flush=True)
