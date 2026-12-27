from twist_p import *
from collections import Counter
from functools import lru_cache
import time
CUBE=bytes(power(a,3) for a in E)
D=(1,4,2,3)
SYM=[(0,5),(1,2,3,4),(6,7,8,9)]
def permutation(A):
    a,b,c,d=A
    pm=[None]*6
    for n,(u,v) in enumerate(LINES):
        e=(u*a+v*c)%5
        f=(u*b+v*d)%5
        k=f or e
        r=pow(k,-1,5)
        ix=LINES.index((e*r%5,f*r%5))
        pm[ix]=(n,bytes(L.index([line[k*i%5] for i in I]) for line in L))
    return pm
def mark_move(t,maps):
    (a,A),(b,B),(c,C),(d,D),(e,E),(f,F)=maps
    return bytes((A[t[a]],B[t[b]],C[t[c]],D[t[d]],E[t[e]],F[t[f]]))
def orbits():
    S=[permutation(h) for h in [(2,0,0,1),(0,1,1,0),(1,0,1,1)]]
    out=[]
    seen=set()
    for k in product(range(10),repeat=6):
        b=bytes(k)
        if b in seen:continue
        seen.add(b)
        acc=[b]
        for z in acc:
            for m in S:
                q=mark_move(z,m)
                if q not in seen:
                    seen.add(q)
                    acc.append(q)
        out.append([b,len(acc)])
    print('mass',len(seen),len(out),Counter(s for b,s in out),flush=True)
    return out
def modulations():
    n=[0]+list(range(1,81))
    for a in J:
        if power(a,4)!=2:continue
        for b in n[1:]:
            c=MUL[2][power(b,77)]
            l=[a,b,power(c,9),c,power(b,9)]
            q=bytes(MUL[2][total(MUL[y][W[-t*i%5]] for t,y in enumerate(l))] for i in I)
            check(set(q)<=set(J),'q over F9')
            yield q
def options():
    for a,b in product(modulations(),repeat=2):
        yield ((a[0],b[0]),(a[1],CUBE[a[4]],b[1],CUBE[b[4]]),(a[2],CUBE[a[3]],b[2],CUBE[b[3]]))
def pick(p):
    s=[]
    for a,b in LINES:
        c,d=(0,1) if a else (1,0)
        z=bytes(p[5*((i*c+j*a)%5)+(i*d+j*b)%5] for i in I for j in I)
        f=(z[5:15].count(0), -z[:5].count(0), z)
        s.append(f)
    return min(s)[-1]
def main():
    t=time.perf_counter()
    O=list(options())
    print('opts',len(set(O)),[len(set(o[i] for o in O)) for i in range(3)],Counter(Counter(o[0] for o in O).values()),flush=True)
    R=orbits()
    print('seconds',time.perf_counter()-t,flush=True)
    P=[(pick(diag(z)),m) for z,m in R]
    print('zeros',Counter((p[:5].count(0),p[5:15].count(0)) for p,m in P))
    print('distinct',len({p[:5] for p,m in P}),len({p[i:i+5] for p,m in P for i in (5,10)}),flush=True)
    print('zeros all',Counter(p.count(0) for p,m in P),flush=True)
    json.dump([(list(p),m) for p,m in P],open('negp.json','w'))
if __name__=='__main__':main()
