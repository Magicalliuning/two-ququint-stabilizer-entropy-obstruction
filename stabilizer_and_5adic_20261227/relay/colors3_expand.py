from colors3 import *
N=25
def side(A,B):return {steps(i,j) for i in A for j in B}
def witnesses(s,A,B):
 left=[q for q in range(25) if q not in A and q not in B]
 F=side(A,B);R=side(B,A)
 def extend(A,B,F,R,r):
  if r==len(left):
   yield A,B
   return
  i=left[r]
  yield from extend(A,B,F,R,r+1)
  a=F|side([i],B);b=R|side(B,[i])
  if not a&b:
   yield from extend(A+(i,),B,a,b,r+1)
  a=F|side(A,[i]);b=R|side([i],A)
  if not a&b:
   yield from extend(A,B+(i,),a,b,r+1)
 yield from extend(A,B,F,R,0)
def nontrivial(s,A,B):
 C=Counter(steps(i,j) for i in A for j in B)
 for d,n in C.items():
  if n!=1:continue
  if any(j in s and (i not in A or j not in B) for i in s for j in (DIR[d][i],)):
   return False
 return True
def records():
 for s in prep():
  for a,b in valid(s):
   for A,B in witnesses(s,a,b):
    yield s,A,B
if __name__=='__main__':
 k=0;h=Counter()
 for s,A,B in records():
  k+=1
  if nontrivial(s,A,B):
   q=(len(s),len(A),len(B))
   if not h[q]:
    print(q,s,A,B,Counter(steps(i,j) for i in A for j in B),flush=True)
   h[q]+=1
 print(k,h)
