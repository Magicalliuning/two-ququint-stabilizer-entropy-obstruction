from negation3 import *
from collections import defaultdict
import json
def time():
    for items in product((9,18),repeat=5):
        yield sum(s<<(5*i) for i,s in enumerate(items))
def spec():
    for sign in product((0,1),repeat=6):
        vs=[0]
        v=5*(1+sign[0])
        vs+=[v,OPP[v]]
        for i,k in enumerate(sign[1:]):
            v=(5*i+1) if not k else 5*((2*i)%5)+3
            vs+=[v,OPP[v]]
        yield vs
def masks():
    union=set()
    dims=Counter()
    for t in time():
        for vs in spec():
            k,w=allowed_ends(positions(t),vs)
            dims[k]+=1
            if w:union.add(w)
    print(dims,len(union),Counter(w.bit_count() for w in union))
    print([positions(w) for w in sorted(union)[:30]])
    return union
if __name__=='__main__':
    u=masks()
    json.dump(list(u),open('mixed_masks.json','w'))
