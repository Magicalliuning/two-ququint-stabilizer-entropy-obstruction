from geometry_probe import *
def pattern(z,s):
    x,y,l,r=z
    return (s,tuple(tuple(sorted([(tuple(i for i in range(5) if (x,y)[d-1][i]==k),n) for k,n in enumerate(layer)])) for d,layer in enumerate((l,r),1)))
def transform(pt,a,b):
    s,layers=pt
    S=tuple(s[(a*i+b)%5] for i in range(5))
    ls=[]
    for d in (1,2):
        u=a*d%5
        f,t=(u,0) if u<3 else (5-u,u)
        L=tuple(sorted((tuple(i for i in range(5) if (a*i+b+t)%5 in g),size) for g,size in layers[f-1]))
        ls.append(L)
    return S,tuple(ls)
def canonical(p):
    return min(transform(p,a,b) for a in range(1,5) for b in range(5))
def good_patterns():
    ans=Counter()
    for z in allpairs():
        for s in fast_shapes(*z):
            if not double_conflict(s,*z):
                ans[canonical(pattern(z,s))]+=1
    return ans
def configurations(p):
    s,layers=p
    # horizontal translation and shear put zero in the first two nonempty rows
    fix={i for i,a in enumerate(s) if a}
    fix=sorted(fix)[:2]
    options=[[t for t in combinations(range(5),k) if j not in fix or 0 in t] for j,k in enumerate(s)]
    for T in product(*options):
        if len({(a-b)%5 for u in T for a in u for b in u})<5:continue
        ok=True
        for d,L in enumerate(layers,1):
            seen=set()
            for edges,h in L:
                allowed={(b-a)%5 for i in edges for a in T[i] for b in T[(i+d)%5]}
                if len(allowed)!=h or seen&allowed:
                    ok=False
                    break
                seen |=allowed
            if not ok:break
        if ok:yield T
if __name__=='__main__':
    g=good_patterns()
    print(len(g),sum(g.values()))
    for p,n in g.items():
        res=list(configurations(p))
        print(n,p,len(res),res[:1])
