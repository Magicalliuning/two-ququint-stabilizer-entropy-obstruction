from half3_signs import *
from local3 import field_checks,power,TWIN
def oper(f,u,v):
 return total(ROOTS[(i*u+s*v)%5][a] for (i,s),a in f.items())
@lru_cache(None)
def inverse(items):
 f=dict(items)
 A={(u,v):oper(f,u,v) for u,v in product(I,repeat=2)}
 if 0 in A.values():return None
 H={(u,v):MUL[2][power(a,79)] for (u,v),a in A.items()}
 return {(i,s):oper(H,i,s) for i,s in product(I,repeat=2)}
def case(R,T,a,b,U,V,L):
 print(R,T,a,b,U,V,len(L))
 specs=[];D=[]
 for i in I:
  q=[]
  for C in L[i]:
   for sign in signs(C,R[i],i not in T):
    f,g=seq(sign,1,i not in T)
    j=(a[0]*i+a[1])%5
    A,B,X,Y=sign
    d2=tuple((s,A[s]*B[(s+2)%5]%3) for s in I if i in T and A[s] and B[(s+2)%5])
    d1=tuple((s,A[s]*B[(s+1)%5]%3) for s in I if i in T and A[s] and B[(s+1)%5])
    req=tuple((s,(Y[s]*X[(s+2)%5])%3) for s in I if not B[s] and not A[(s+2)%5])
    q.append((f[j:]+f[:j],g[j:]+g[:j],d1,d2,req))
  D.append(len(q));specs.append(set(q))
 print('sizes',D,list(map(len,specs)))
 ct=Counter()
 for tbl in product(*specs):
  ct[0]+=1
  G=tbl[0][1]
  if any(r[1]!=G for r in tbl):continue
  ct[1]+=1
  k=next(i for i in I if G[i])
  if any((sum(row[0][j] for row in tbl)*G[k])%3!=int(j==k) for j in range(1,5)):continue
  ct[2]+=1
  if sum(z for p in tbl for s,z in p[2])%3:continue
  ct[3]+=1
  f2=tuple(((i,s),x) for i,p in enumerate(tbl) for s,x in p[3])
  inv=inverse(f2)
  if not inv:continue
  ct[4]+=1
  if any(inv[i,s]!=y for i,p in enumerate(tbl) for s,y in p[4]):continue
  ct[5]+=1
  if ct[5]==1:print('SURVIVE',tbl,flush=True)
 print(ct)
if __name__=='__main__':
 S=list(survivors())
 for q in S[-2:]:case(*q)
