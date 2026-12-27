from anti_neg_probe import *
from functools import lru_cache
def fn(d,E):
    return tuple(x for x in G if next(iter(theta([x],d))) in E)
@lru_cache(None)
def small(E):
    if len(E)<4 or len(set(i//5 for i in E))<4:return False
    for t in combinations(I,3):
        Z=[times(5*x+1,k) for x in t for k in range(1,5)]
        n,w=allowed_ends(E,Z)
        if w==bits(E):return True
    return False
@lru_cache(None)
def opts(E):
    Glist=[(0,)]+[tuple(times(a,k) for k in range(1,5)) for a in RAYS]
    full=bits(E)
    good=[]
    for c in range(128):
        if 5-(c&122).bit_count()>len(set(i//5 for i in E))-1:continue
        Z=[x for j,a in enumerate(Glist) if not (c>>j&1) for x in a]
        k,v=allowed_ends(E,Z)
        if v==full:good.append(c)
    return good
def test():
    cases=json.load(open('antineg_shapes.json'))
    C=Counter()
    good=[]
    for A,j,n in cases:
        f={d:[i for i in A if OPP[add(i,d)] in A] for d in G}
        if any(len(x)==1 for x in f.values()):continue
        C[1]+=1
        both=[d for d in REPS if f[d] and f[OPP[d]]]
        if any(not (small(fn(d,f[d])) or small(fn(d,f[OPP[d]]))) for d in both):continue
        C[2]+=1
        if any(not any(not (a&b) for a in opts(fn(d,f[d])) for b in opts(fn(d,f[OPP[d]]))) for d in both):continue
        C[3]+=1
        good.append((A,len(both),n))
    print(C,len(good),good[:35],flush=True)
if __name__=='__main__':test()
