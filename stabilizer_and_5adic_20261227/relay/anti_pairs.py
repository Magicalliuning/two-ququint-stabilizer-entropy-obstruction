from negation_lift import *
from collections import Counter
from itertools import product
from negation3 import bits,OPP,add,REPS
def make(direction,s):
    a,b=direction
    c,d=(0,1) if a else (1,0)
    return bytes(s[5*((i*c+x*a)%5)+(i*d+x*b)%5] for i in I for x in I)
def test(p,i):
    vals=[]
    for t in I:
        c=total(MUL[p[5*i+s]][p[5*(-i%5)+(s+t)%5]] for s in I)
        if c not in (1,2):return False
        if c==2 and any(p[5*j+s] and p[5*((j-2*i)%5)+(s+t)%5] for j in I for s in I if j!=i):return False
        vals.append(c)
    return vals
def axial(P):
    found=[]
    d=Counter()
    for p,n in P:
        for L in LINES:
            r=make(L,p)
            z=[test(r,i) for i in (1,2)]
            if any(z):
                d[str(z)]+=1
                for i,t in enumerate(z,1):
                    if t:
                        T=bytes(r[5*(i*j%5)+s] for j in I for s in I)
                        found.append((T,t))
    print(len(found),d,flush=True)
    print([(list(p[:15]),t) for p,t in found[:6]])
    print('row sizes',Counter(tuple(5-p[5*j:5*j+5].count(0) for j in (0,1,2)) for p,t in found))
    return found
if __name__=='__main__':
    P=[(bytes(p),n) for p,n in json.load(open('negp.json'))]
    found=axial(P)
    json.dump([[list(p),t] for p,t in found],open('anti_pairs.json','w'))
