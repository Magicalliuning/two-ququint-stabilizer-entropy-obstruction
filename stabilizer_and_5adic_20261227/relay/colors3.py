from three_diag import *
def prep():
 d={}
 for p,n in arr():
  s=tuple(i for i,a in enumerate(p) if a)
  d[s]=p
 return d
def steps(i,j):
 x,y=P[i];a,b=P[j]
 return ind(a-x,b-y)
D=[[1<<steps(i,j) for j in range(25)] for i in range(25)]
def valid(s):
 def rec(A,B,F,R):
  t=len(A)+len(B)
  if t==len(s):
   if B:yield A,B
   return
  i=s[t]
  g=h=0
  for j in B:g|=D[i][j];h|=D[j][i]
  if not ((F|g)&(R|h)):yield from rec(A+(i,),B,F|g,R|h)
  g=h=0
  for j in A:g|=D[j][i];h|=D[i][j]
  if not ((F|g)&(R|h)):yield from rec(A,B+(i,),F|g,R|h)
 yield from rec(s[:1],(),0,0)
 for i in range(25):
  if i in s:continue
  g=h=0
  for j in s:g|=D[j][i];h|=D[i][j]
  if not g&h:yield s,(i,)
if __name__=='__main__':
 d=prep();print(len(d));out=Counter()
 for s in d:
  V=list(valid(s))
  for A,B in V:out[(len(s),min(len(A),len(B)),len(A)+len(B)-len(s))]+=1
  if V and len(V)<6:print(s,V)
 print(out)
