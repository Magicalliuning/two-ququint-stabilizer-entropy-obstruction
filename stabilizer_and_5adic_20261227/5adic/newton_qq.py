from itertools import product
from collections import defaultdict
from math import factorial
def addvec(i,j):return tuple(a+b for a,b in zip(i,j))
def mul(p,q):
    D=defaultdict(int)
    for a,v in p.items():
        for b,w in q.items():
            u=addvec(a,b)
            if max(u[:6])>=5:continue
            D[u]=(D[u]+v*w)%5
    return {k:v for k,v in D.items() if v}
def E(p,z):
    D={z:1}
    t=D
    for i in range(1,5):
        t=mul(t,p)
        for k,v in t.items():D[k]=(v*pow(factorial(i),-1,5)+D.get(k,0))%5
    return D
def qq(S,base=0,B=3):
    z=(0,)*(6+len(S)); q={z:1}
    if base:q[(1,)+z[1:]]=1
    for dir in range(2):
        x,y=1-dir,dir
        q=mul(q,E({(x,y,x,y,0,0)+z[6:]:1},z))
        d={}
        for n,(i,j) in enumerate([(0,B)]+S):
            c=(j if dir else i)
            if c:
                d[(i-x,j-y,0,0,x,y)+tuple(int(l+1==n) for l in range(len(S)))]=1 if c==5 else c
        q=mul(q,E(d,z))
    p={k[2:]:v for k,v in q.items() if k[:2]==(4,4)}
    a={(0,0)+k:v for k,v in p.items()}
    b={k:v*(-1)**sum(k[2:6]) for k,v in a.items()}
    return {t[2:]:v for t,v in mul(a,b).items() if v}
def check(C):
    pats=defaultdict(dict)
    for t,v in C.items():pats[t[:4]][t[4:]]=v
    pure=[(k,next(iter(v))) for k,v in pats.items() if len(v)==1]
    return len(pats),pure
if __name__=='__main__':
    for s in [[(i,j)] for i in range(1,5) for j in range(3) if i+j>=3]+[[(5,0)],[(2,2),(4,1)],[(1,2),(2,1),(3,0)]]:
        for base in range(2):
            n,pure=check(qq(s,base))
            print(s,base,n,pure[:2])

