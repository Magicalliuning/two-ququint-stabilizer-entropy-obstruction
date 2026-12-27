from local11_probe import *
from local_line_probe import make
def perms():
    ix={a:i for i,a in enumerate(labels)}
    ix.update({(-x%5,-y%5):i for i,(x,y) in enumerate(labels)})
    return sorted({tuple(ix[(a*u+b*v)%5,(c*u+d*v)%5] for u,v in labels)
                   for a,b,c,d in product(range(5),repeat=4) if (a*d-b*c)%5==1})
def allprofiles():
    g=perms()
    reps=list(orbit_reps())
    out={}
    for t in (3,4,6,10):
        r=set(v for x,k in reps for v in compatible(x,t))
        out[t]=sorted({tuple(v[i] for i in perm) for v in r for perm in g})
        out[-t]=sorted({min(tuple(v[i] for i in perm) for perm in g) for v in r})
        print('profiles',t,len(out[t]),len(out[-t]),flush=True)
    return out
def profiles():
    plus,mul,hset,twin,w,inv=make(11)
    ps=[inv([1,a,b,twin[b],twin[a]]) for a,b in product(hset,repeat=2)]
    P=[v for v in ps if not v[0]]
    tab=set()
    for v in product(hset,repeat=4):
        h=(1,)+v
        A=inv(h);B=inv([twin[h[-i%5]] for i in range(5)])
        if A[0] or B[0]:continue
        tab.add(tuple(mul[a][b] for a,b in zip(A[1:],B[1:])))
    print('p',P,len(tab))
    return P,tab
def joint(ts,tab,pro):
    ls=sorted(range(4),key=lambda i:len(pro[ts[i]]))
    tabs=[set(tuple(v[i] for i in ls[:j]) for v in tab) for j in range(1,5)]
    def match(a,prefixes,depth):
        return [t for t in a if all(r+(s,) in tabs[depth] for r,s in zip(prefixes,t))]
    rows=[pro[k if j else -k] for j,k in enumerate(ts[i] for i in ls)]
    masks=[]
    for i,rr in enumerate(rows):
        m=defaultdict(int)
        for k,v in enumerate(rr):
            for a,s in enumerate(v):
                m[a,s]|=1<<k
        masks.append(m)
    sizes=[0]*4
    def rec(d,pr):
        ok=(1<<len(rows[d]))-1
        for i,q in enumerate(pr):
            ok&=sum(masks[d][i,s] for s in (0,1,3,5,9) if q+(s,) in tabs[d])
            if not ok:return
        while ok:
            x=ok&(-ok);ok-=x
            v=rows[d][x.bit_length()-1]
            sizes[d]+=1
            ps=[q+(s,) for q,s in zip(pr,v)]
            if d<3:rec(d+1,ps)
            elif sizes[3]<3:print('solution',ls,ps)
    rec(0,[()]*12)
    print('depths',ts,ls,sizes,flush=True)
P,tab=profiles()
pro=allprofiles()
for v in P:
    joint(v[1:],tab,pro)
