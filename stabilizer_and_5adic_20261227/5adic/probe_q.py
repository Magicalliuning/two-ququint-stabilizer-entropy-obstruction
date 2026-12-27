from probe_m import *
from math import factorial
from collections import defaultdict
def adj(Z):
 return {(4-i,4-j):int(a)*pow(factorial(4-i)*factorial(4-j),-1,5)%5 for (i,j),a in np.ndenumerate(Z) if a}
def qt(P,H):
 X,Y=grad(H)
 T=defaultdict(int)
 U=P
 for i in range(5):
  V=U
  for j in range(5):
   for (a,b),w in adj(V).items():
    T[a,b,i,j]=w*pow(factorial(i)*factorial(j),-1,5)%5
   V=mul(V,Y)
  U=mul(U,X)
 return T
def cq(T,U):
 W=defaultdict(int)
 for (a,b,c,d),v in T.items():
  for (e,f,g,h),w in U.items():
   k=(a+e,b+f,c+g,d+h)
   if max(k)<5:W[k]+=v*w*(-1)**(e+f+g+h)
 return {z:int(w%5) for z,w in W.items() if w%5}
if __name__=='__main__':
 for u,v,w in [(1,1,1),(0,0,1),(1,0,1)]:
    P=poly({(0,0):1,(1,0):u,(0,1):v,(1,1):w})
    H=allowed(u,v,w,4)[-1][0];T=qt(P,H);print(u,v,w,'len',len(T),cq(T,T))
    for x in [1,0]:
        aa=[]
        for a,b,c,d in product(range(5),repeat=4):
            h=(H*x+poly({(3,0):a,(2,1):b,(1,2):c,(0,3):d}))%5
            U=qt(P,h)
            if not cq(U,U):aa.append((a,b,c,d))
        print(x,len(aa),aa[:13])

