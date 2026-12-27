from half3_patterns import *
def subset(t):
 for v in product((0,1),repeat=len(t)):yield {q for q,h in zip(t,v) if h}
def classes(r,T):
 p=prof(r)
 if T is None:
  empty=sorted(set(I)-p)
  for k in product(range(3),repeat=len(empty)):
   yield p|{j for j,n in zip(empty,k) if n==1},p|{j for j,n in zip(empty,k) if n==2},set(),set()
 else:
  a,b=map(set,T)
  empty=sorted(set(I)-a-b)
  for x in subset(empty):
   for y in subset(empty):
    yield a,b,x|(p&b),y|(p&a)
def cross(C,d,isintegral=False):
 a,b,x,y=C
 if isintegral:return {s for s in I if (s+d)%5 in a and s in b}
 return {s for s in I if ((s+d)%5 in a and s in y) or ((s+d)%5 in x and s in b)}
def trans(q,k):return {(s+k)%5 for s in q}
def shape(i,L,X):
 if L=='absent':return None
 if L=='full':return set()
 return trans(X,L[0]*i)
@lru_cache(None)
def site(r,T,first,second):
 result=[]
 for C in classes(r,T):
  if first is not None and cross(C,1,T is None)!=first:continue
  if second is not None and cross(C,2,T is None)!=second:continue
  result.append(C)
 return result
def sig(g):
 return None if g is None else frozenset(g)
def profile(R,T,a,b,X,Y):
 allrows=[site(R[i],T.get(i),sig(shape(i,a,X)),sig(shape(i,b,Y))) for i in I]
 return allrows if all(allrows) else []
def survivors():
 for p in sorted(coeffs()):
  S=split(p)
  for R in sorted(scales(S)):
   for T,a,b in rough(R):
    X=delta(R,T,1,a);Y=delta(R,T,2,b)
    for U,V in product(X,Y):
     L=profile(R,T,a,b,U,V)
     if L:
      yield R,T,a,b,U,V,L
if __name__=='__main__':
 ct=Counter();t=monotonic()
 for R,T,a,b,U,V,L in survivors():
  j=(len(T),str(a) if type(a)!=tuple else 'line',str(b) if type(b)!=tuple else 'line')
  if not ct[j]:
   print(j,R,T,a,b,U,V,list(map(len,L)),flush=True)
  ct[j]+=1
 print('end',monotonic()-t,sum(ct.values()),ct)
