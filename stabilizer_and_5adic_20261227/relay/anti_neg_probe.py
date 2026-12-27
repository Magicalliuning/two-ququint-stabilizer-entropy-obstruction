from negation3 import *
from itertools import combinations
from collections import Counter
import json
def theta(t,d):
    return sorted(add(times(1 if d>=5 else 5,i//5),times(d,i%5)) for i in t)
def reflect(t):
    return tuple(sorted(add(OPP[i],4) for i in t))
def maxima(X):
    return [v for v in X if not any(w!=v and (w&v)==v for w in X)]
def masks():
    S=set()
    P=set()
    for c in product(range(3),repeat=5):
        f=[s for s in I if c[s]==1 and c[(s+1)%5]==2]
        if all((c[s]+c[-s%5])%3==0 for s in I):
            S.add(bits(f))
        P.add(bits(f))
    print('maxima',maxima(S),maxima(P),flush=True)
    small=set()
    allker=Counter()
    col=Counter()
    examples=[]
    for a,b,c in product(maxima(S),maxima(P),maxima(P)):
        mask=a|(b<<5)|(c<<10)
        mask|=bits(reflect(positions(mask)))
        for t in combinations(I,3):
            Z=[add(times(5*x+1,k),0) for x in t for k in range(1,5)]
            dim,w=allowed_ends(positions(mask),Z)
            allker[dim]+=1
            v=w
            while v:
                if bits(reflect(positions(v)))==v:
                    small.add(v)
                v=(v-1)&w
    print('ker',allker,'small',len(small),Counter(t.bit_count() for t in small),flush=True)
    return {d:{bits(theta(positions(u),d)) for u in small} for d in range(1,25)}
def act(a,b,c,d):
    return [(a*(x//5)+b*x)%5*5+(c*(x//5)+d*x)%5 for x in G]
def orbits():
    shifts=[act(2,0,0,1),act(0,1,1,0),act(1,0,1,1)]
    seen=set()
    o=[]
    for c in product(range(3),repeat=12):
        t=bits(i if j==1 else OPP[i] for i,j in zip(REPS,c) if j)
        if not t or t in seen:continue
        todo=[t]
        seen.add(t)
        for a in todo:
            s=positions(a)
            for b in shifts:
                z=bits(b[j] for j in s)
                if not z in seen:
                    seen.add(z)
                    todo.append(z)
        o.append((positions(t),len(todo)))
    print('orbits',len(o),len(seen),flush=True)
    return o
def investigate():
    small=masks()
    good=[]
    cs=Counter()
    for A,n in orbits():
        f=[bits(i for i in A if OPP[add(i,d)] in A) for d in G]
        both=[d for d in REPS if f[d] and f[OPP[d]]]
        if any(f[d] not in small[d] and f[OPP[d]] not in small[OPP[d]] for d in both):continue
        cs[len(A),bool(both),min(t.bit_count() for t in f if t)]+=1
        good.append((A,len(both),n))
    print('first',len(good),cs,flush=True)
    print('no singles',[(A,j) for A,j,n in good if all(sum(OPP[add(a,d)] in A for a in A)!=1 for d in G)][:22],flush=True)
    json.dump(good,open('antineg_shapes.json','w'))
    P=json.load(open('negp.json'))
    cnt=Counter()
    for p,n in P:
        cnt[min(sum(bool(p[i] and p[add(i,d)]) for i in G) for d in REPS)]+=1
    print('P minimum',cnt,flush=True)
if __name__=='__main__':investigate()
