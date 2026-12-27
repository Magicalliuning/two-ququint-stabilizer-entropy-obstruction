from global3_single import *
from half3_patterns import split
from collections import Counter
I=range(5)
def cnt(r,s):return tuple(sum(r[i]*s[(i+t)%5] for i in I)%3 for t in I)
def size(r):return sum(bool(v) for v in r)
def profiles(R,i,j):
 d=(j-i)%5
 A=cnt(R[i],R[j])
 if not all(A):return 0
 for t,c in enumerate(A):
  if c==2:
   if any(R[k][x]*R[(k+d)%5][(x+t)%5] for k in I if k!=i for x in I):return 1
 return 2
def collect():
 for p in sorted(coeffs()):
  R=split(p)
  for i in I:
   for j in I:
    if i!=j and profiles(R,i,j)==2:yield R,i,j
if __name__=='__main__':
 q=Counter();ct=Counter();C=Counter()
 for p in sorted(coeffs()):
  R=split(p)
  for i,j in product(I,repeat=2):
   if i==j:continue
   k=profiles(R,i,j)
   ct[k]+=1
   if k!=2:continue
   a=R[i];b=R[j]
   c=cnt(a,b)
   x=(size(a),size(b),c.count(2))
   if not q[x]:print(x,a,b,c, sum(map(size,R)))
   q[x]+=1
   C[tuple(sorted(map(size,R)))]+=1
 print('counts',ct,q,C)
