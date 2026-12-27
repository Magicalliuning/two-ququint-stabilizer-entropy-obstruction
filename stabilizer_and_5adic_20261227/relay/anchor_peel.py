from anchor3_probe import *
def Ps():
 S=set()
 for p in ps():
  T=[(u,L[0]) for u,L in [(u,[i for i,j in enumerate(ACT[u]) if p[i] and p[j]]) for u in NONZERO] if len(L)==1 and u!=1 and u!=4]
  for d,a in T:
   q=ACT[d][a]
   if q==1:S.add(tuple(p[i] for i in move(STEP[1][a],4,1)))
   if a==0:S.add(tuple(p[i] for i in move(d,1,0)))
 return S
if __name__=='__main__':
 S=Ps()
 print(len(S))
 for p in S:
  print('normal',describe(p));print('pairs')
  for d in NONZERO:
   if d in (1,5):continue
   O={j for j in ALL if p[j] and p[ACT[d][j]]}
   E={0,STEP[d][1],STEP[d][5]}
   s=STEP[d][1];t=STEP[d][5]
   print(d,'P',sorted(O),'E',sorted(E),'r',p[s],p[t],sum(p[i]*p[ACT[d][i]] for i in E)%3,'FULL' if O<=E else '')
