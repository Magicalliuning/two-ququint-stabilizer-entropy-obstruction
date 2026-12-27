from negation_lift import *
from itertools import product
from collections import Counter,defaultdict
def rays():
    for j in I:
        for t in product(J,repeat=4-j):
            yield bytes(j)+bytes((1,))+bytes(t)
def spec(z):
    return [total(MUL[MUL[z[i]][CUBE[z[(i+u)%5]]]][W[t*(i+3*u)%5]] for i in I) for u,t in product(I,repeat=2)]
def rank_data():
    v=list(rays())
    A=J[4]
    assert power(A,4)==2
    grid=[(x,spec(x)) for x in v]
    zlist=[x for x,h in grid]+[bytes(MUL[u][A] for u in x) for x,h in grid]
    table=[[0]*81 for _ in range(25)]
    for i,(z,h) in enumerate(grid):
        for u,t in product(I,repeat=2):
            q=h[(-u%5)*5+(-t%5)]
            table[5*u+t][q]|=1<<i
            table[5*u+t][NEG[q]]|=1<<(i+len(grid))
    inv=[MUL[2][power(i,79)] for i in E]
    C=Counter()
    O=[]
    for x,h in grid:
        if x.count(0)>1:continue
        b=(1<<(len(grid)*2))-1
        for m,d in zip(table,h):
            if not d:continue
            b&=m[inv[d]]
            if not b:break
        if b:
            C[5-x.count(0),25-h.count(0)]+=b.bit_count()
            while b:
                r=b&-b
                b-=r
                z=zlist[r.bit_length()-1]
                for norm in J:
                    if power(norm,4)!=1:continue
                    y=bytes(MUL[t][norm] for t in z)
                    p=bytes(MUL[t][CUBE[v]] for t,v in zip(x,y))
                    O.append((x,y,p,h))
    print(C,len(O),flush=True)
    return O
def combine(O):
    xdict=defaultdict(set)
    for x,z,p,h in O:
        xdict[p].add((x,z,tuple(sum(bool(t) for t in h[5*i:5*i+5]) for i in I)))
    print('numcolumns',len(xdict),Counter(map(len,xdict.values())),flush=True)
    data=json.load(open('mixed_p.json'))
    good=[]
    C=Counter()
    for j,(p,m) in enumerate(data):
        s=[]
        for a in (1,2):
            P=bytes(p[a::5])
            opts=xdict.get(P,set())
            allowed=[]
            for x,z,counts in opts:
                if any(counts[u]==5 and any(p[5*i+k] and p[5*((i+u)%5)+(k-2*a)%5] for i in I for k in I if k!=a) for u in I):continue
                allowed.append((x,z,counts))
            if allowed:
                s.append(a)
                C['opts']+=len(allowed)
                for x,z,counts in allowed:C[tuple(counts)]+=1
        if s:
            C[('columns',len(s))]+=1
            good.append((p,s))
    print('compatible',C,flush=True)
    print(good[:3])
    json.dump(good,open('anti_column.json','w'))
def singlep():
    from negation3 import add
    for p,n in json.load(open('mixed_p.json')):
        u={d:[i for i in range(25) if p[i] and p[add(i,d)]] for d in range(1,25)}
        if any(len(v)==1 for v in u.values()):
            print('single case',p,[(d,v) for d,v in u.items() if len(v)==1],flush=True)
if __name__=='__main__':
    singlep()
    A=rank_data()
    combine(A)
