from local3 import *
from collections import Counter

def time():
    single=set(); double=set()
    for a in product(F,repeat=5):
        left=tuple(i for i in I if a[i]==1 and a[(i+1)%5]==2)
        right=tuple((-i)%5 for i in I if a[i]==1 and a[(i-1)%5]==2)
        if a[1:]==a[:0:-1]:
            single.add(frozenset(left))
        double.add(frozenset(left+tuple(5+j for j in right)))
    def maxima(S):
        return sorted(sorted(a) for a in S if not any(a<b for b in S))
    return maxima(single),maxima(double)

ALL=set(range(25))
H=[[W[(s//5*(v//5)+s%5*(v%5))%5] for s in ALL] for v in ALL]
INV=bytes(power(i,79) for i in E)
def nullspace(vert,g):
    V={}
    for s in g:
        a=bytes(H[v][s] for v in vert)+bytes(int(j==s) for j in g)
        for i in V:
            if a[i]:
                mul=MUL[NEG[a[i]]]
                a=bytes(ADD[x][mul[y]] for x,y in zip(a,V[i]))
        i=next((i for i in range(len(vert)) if a[i]),None)
        if i is None:
            yield a[len(vert):]
        else:
            V[i]=a.translate(MUL[INV[a[i]]]+bytes(175))
def smasks():
    for bit in product((1,2),repeat=6):
        yield sorted({5*bit[0],25-5*bit[0]}|{5*((i*b*k)%5)+b*k%5 for i,b in enumerate(bit[1:]) for k in (1,-1)})
def tmasks():
    A,B=time()
    for a,b,c in product(A,B,B):
        yield a+[k+(5 if k<5 else 15) for k in b]+[k+(10 if k<5 else 10) for k in c]

if __name__=='__main__':
    print(time(),flush=True)
    groups=Counter()
    had=set()
    for g in tmasks():
        for S in smasks():
            ker=list(nullspace(sorted(ALL-set(S)),g))
            groups[len(g),len(ker)]+=1
            if ker:
                w=tuple(sorted(x for i,x in enumerate(g) if any(a[i] for a in ker)))
                if w not in had and len(had)<15: print(w,S,ker)
                had.add(w)
    print(groups,len(had),Counter(map(len,had)))
