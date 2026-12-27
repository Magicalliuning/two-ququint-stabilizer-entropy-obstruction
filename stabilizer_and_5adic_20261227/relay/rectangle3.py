from itertools import product
from collections import Counter
I=range(5)
def graph(s):
 # i=1 first point, i=2 next, i=3 third, i=4 fourth
 v=(s[2]-s[1])%5
 w=(s[3]-s[1])%5
 if (s[1]+s[4]-s[2]-s[3])%5 or (w-2*v)%5==0:return None
 return {((1+x+2*y)%5,(s[1]+v*x+w*y)%5):(x,y) for x,y in product(I,repeat=2)}
def shapes(s,k):
 # k=0 star x single or k=1 star y single
 a=[set()]+[{s[i],(s[i]-k[i])%5} for i in range(1,5)]
 b=[set()]+[{(s[i]+1)%5,(s[i]+2-k[i])%5} for i in range(1,5)]
 return a,b
def G(R,free,row=(1,)*5):
 U=[0,0,None,None,None];V=U[:]
 for j in I:
  x,y=R[0,j]
  if x<2:V[y]=row[j]
  if y<2:U[x]=row[j]
  if x==3:U[3]=free;V[y]=row[j]-free
 assert None not in U+V,(R,U,V)
 return [[-1 if free==3 and i and 3 in R[i,j] else int(not ((U[R[i,j][0]]+V[R[i,j][1]])%3)) for j in I] for i in I]
def possible(a,b,rules,p=None):
 # 0..4 X, 5..9 Y,10 zero,11 height
 le=[1<<i for i in range(12)];lt=[]
 def bound(i,j,k):
  if k>=0:le[j]|=1<<i
  if k<=0:le[i]|=1<<j
  if k:lt.append((i,j))
 bound(11,10,1)
 for j in I:
  bound(j,10,int(j not in a))
  bound(5+j,11,-int(j not in b))
  if p is None:le[5+j]|=1<<j
  else:bound(j,5+j,int(not p[j]))
 for d,y in rules:
  for j in I:
   bound((j+d)%5,5+j,y[j])
 for i in range(12):
  for j in range(12):
   if le[j]>>i&1:le[j]|=le[i]
 return not any(le[i]>>j&1 and le[j]>>i&1 for i,j in lt)
def sources():
 for x in range(1,5):
  s=[0,0,0,x,x]
  R=graph(s)
  for k in product((0,1),repeat=4):
   k=(0,)+k
   t=[(a-b)%5 for a,b in zip(s,k)]
   Q=graph(t)
   if Q:yield s,k,t,R,Q
def tests():
 ct=Counter();states=[]
 for s,k,t,R,Q in sources():
  ct[0]+=1
  A,B=shapes(s,k)
  for u,v in product(range(4),repeat=2):
   ct[1]+=1
   f=G(R,u);g=G(Q,v)
   if not all(possible(A[i],B[i],[(1,f[i]),(2,g[i])]) for i in range(1,5)):continue
   ct[2]+=1
   if not any(possible(A[i],B[i],[(1,f[i]),(2,g[i])],p) for i in range(1,5)
       for p in product((0,1),repeat=5) if 0<sum(p)<=2 and
       any(len(E)==2 and all(not x or j in E for j,x in enumerate(p)) for E in (A[i],B[i]))):continue
   ct[3]+=1
   states.append((s,k,t,u,v))
 print('both',ct,states[:3])
 ct=Counter()
 for x in range(1,5):
  s=[0,0,0,x,x]
  R=graph(s)
  for u in range(4):
   f=G(R,u)
   ct[0]+=1
   if not all(possible({s[i]},{(s[i]+1)%5},[(1,f[i])]) for i in range(1,5)):continue
   ct[1]+=1
 print('one',ct)
if __name__=='__main__':tests()
