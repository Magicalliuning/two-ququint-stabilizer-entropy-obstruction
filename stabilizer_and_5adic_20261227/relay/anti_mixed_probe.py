from negation3 import *
from collections import Counter
from functools import lru_cache
from reflection_rows import forbidden
def mirror(t):
    return (t//5)*5+(-t)%5
def classes():
    move=[]
    for a,b,c in [(2,1,0),(1,2,0),(1,1,1)]:
        move.append([((i//5*a+c)%5)*5+(b*i%5) for i in G])
    seen=set()
    out=[]
    R=[bits(q for q in x if q) for x in product((0,1,4),(0,2,3))]
    for value in product(R,repeat=5):
        t=sum(s<<(i*5) for i,s in enumerate(value))
        if not t or t in seen:continue
        todo=[t];seen.add(t)
        for z in todo:
            for s in move:
                nxt=bits(s[i] for i in positions(z))
                if nxt not in seen:
                    seen.add(nxt);todo.append(nxt)
        out.append((positions(t),len(todo)))
    return out
def fmask(A):
    return [tuple(i for i in A if mirror(add(i,d)) in A) for d in G]
@lru_cache(None)
def possible(E):
    if len(set(i//5 for i in E))<4:return False
    for row in forbidden():
        k,w=allowed_ends(E,row)
        if w==bits(E):return True
    return False
def rough(A):
    f=fmask(A)
    if any(len(x)==1 for x in f):return 0
    for d in range(1,25):
        e=mirror(d)
        if not f[d] or not f[e]:continue
        if len(set(i//5 for i in f[d]))+len(set(i//5 for i in f[e]))<7:return 1
    for d in range(5,25,5):
        if f[d] and not possible(f[d]):return 2
    return 3
def support(data):
    out=Counter()
    for p,m in data:
        vals=[sum(bool(p[i] and p[add(i,d)]) for i in G) for d in REPS]
        out[min(vals)]+=1
    return out
if __name__=="__main__":
    data=classes()
    print(len(data),sum(n for A,n in data),flush=True)
    raw=[(A,rough(A),n) for A,n in data]
    print(Counter(r for A,r,n in raw),flush=True)
    good=[(A,n) for A,r,n in raw if r==3]
    print(good[:25],Counter(len(A) for A,n in good),flush=True)
    import json
    json.dump(good,open('mixed_good.json','w'))
    P=json.load(open('mixed_p.json'))
    print('p',support(P))
