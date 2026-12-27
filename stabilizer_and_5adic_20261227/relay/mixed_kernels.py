from mixed_probe import *
from twist_masks import canon,projective,nullspace
from collections import Counter
def stage():
    basis=set()
    for t in time():
        for vs in spec():
            K=[]
            for v in nullspace(vs,positions(t)):
                c=bytearray(25)
                for x,y in zip(positions(t),v):c[x]=y
                K.append(bytes(c))
            if K:basis.add(canon(K))
    C=Counter()
    for B in sorted(basis,key=lambda b:-len(b)):
        if any(any(b[x] for x in range(1,25,5)) for b in B):continue
        s=[tuple(tuple(b[x] for x in range(j,25,5)) for j in (0,3)) for b in B]
        C[len(B)]+=1
        if C[len(B)]<=3:
            print(len(B),s,flush=True)
    print(C)
    V=set()
    for B in basis:
        if any(any(b[x] for x in range(1,25,5)) for b in B):continue
        V.update(projective(B))
    C=Counter()
    for v in V:
        a=tuple(i for i in I if v[5*i])
        b=tuple(i for i in I if v[5*i+3])
        C[len(a),len(b),len(set(a+b))]+=1
    print(len(V),C,flush=True)
    json.dump([list(v) for v in V],open('mixed_vectors.json','w'))
stage()
