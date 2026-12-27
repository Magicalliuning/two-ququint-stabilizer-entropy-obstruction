from descent3 import *
from pole3_second import BLOCKS
from global3_single import coeffs,uniq
from collections import Counter
import time
def rows(E,D):
 return tuple(sorted([len(t&set(E)) for t in D if t.intersection(E)]))
def occ(A,B):
 h=terms(A,B)
 if not all(len(L)>=2 for L in h.values()):return None
 for j,L in enumerate(DIRECTIONS):
  if L.isdisjoint(h):
   return rows(A,BLOCKS[j]),rows(B,BLOCKS[j]),j
 raise ValueError('undropped')
def profiles():
 R=Counter();seen={}
 for T,n in sign_classes():
  for A,B in extensions(T):
   q=occ(A,B)
   if q:
    a,b,j=q
    R[(a,b)]+=1
    seen[a,b]=(A,B,j)
 print(R)
 for k,(A,B,j) in seen.items():
  print(k,A,B,j)
def header(P):
 return tuple(''.join(map(str,p)) for p in P)
if __name__=='__main__':profiles()
