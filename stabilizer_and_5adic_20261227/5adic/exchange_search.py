"""<worker-node>. Exploratory constrained dual, z symmetric with rank <=2. No unrestricted SOS."""
from parity_search import *
import parity_search as ps
from itertools import combinations,permutations
def pair(x,y):return min(x,y),max(x,y)
def exchange(which):
    reps=list(combinations_with_replacement(range(5),2))
    mapping={(x,y):(reps.index(pair(x,y)),1) for x,y in product(range(5),repeat=2)}
    size=[2-(x==y) for x,y in reps]
    perms=np.array([[reps.index(pair((a*x+b)%5,(a*y+b)%5)) for x,y in reps]
                  for a,b in product(range(1,5),range(5))],np.int32)
    E=np.array([(x+y,x*x+y*y) for x,y in reps])%5
    return mapping,size,perms,E
def gen_minor(o):
    E=o.E;data=[];n=o.n
    for x,y in combinations_with_replacement(combinations(range(5),3),2):
        M=Counter()
        for p in permutations(range(3)):
            c=(-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])
            m=tuple(o.mapping[x[i],y[p[i]]][0]for i in range(3))
            M[tuple(sorted(m))]+=c
        for j in range(n):
            data.append({o.midx[tuple(sorted(m+(j,)))]:e for m,e in M.items() if e})
    return data
def constraints(o):
    E=o.E;W=o.raw*o.weight
    s=code(normsum(o.m,E))
    rows=gen_minor(o)
    assert all(len(set(s[j] for j in r))==1 for r in rows)
    A=[]
    for q in np.unique(s):
        I=np.nonzero(s==q)[0]
        H=[r for r in rows if s[next(iter(r))]==q]
        M=np.array([[r.get(i,0)/np.sqrt(W[i])for i in I] for r in H])
        L,d,R=la.svd(M,full_matrices=False)
        k=np.sum(d>1e-8)
        Q=np.eye(len(I))-R[:k].T@R[:k]
        assert la.norm(M@Q)<1e-9
        J=o.idx[I[:,None],I]
        A.append((I,J,Q,k))
    say('minors',len(rows),'rank',sum(r[-1] for r in A))
    def proj(y):
        z=np.empty_like(o.w)
        y0=o.w*y[o.ri]
        for I,J,Q,k in A:z[J]=Q@y0[J]@Q
        return o.contract(z)
    return proj,A
def prepare():
    ps.parity=exchange
    o,B=prepare_parity('exchange',4)
    proj,A=constraints(o)
    y=proj(o.C)
    assert la.norm(proj(y)-y)<1e-10
    return o,B,proj,A
def solve(L,steps,path=None):
    o,B,proj,A=prepare()
    v=proj(o.C-L*o.I)
    cnt=0
    def cost(y):
        nonlocal cnt
        cnt+=1
        y=proj(y)
        g=np.zeros_like(y);h=0.
        for Q in B:
            a,b=Q.cone(y);h+=a;g+=b
        f=.5*h-y@v;g=proj(g)-v
        if cnt in (1,5,10,20) or cnt%40==0:
            say(cnt,'f',f,'|g|',la.norm(g),'norm',la.norm(y),'trace',y@o.I,'ranks',[Q.F.shape[1] for Q in B])
        if la.norm(y)>1e6:raise ArithmeticError('large dual')
        return f,g
    init=v if not path else np.load(path)['y']
    r=opt.minimize(cost,init,jac=True,method='L-BFGS-B',options=dict(maxiter=steps,maxcor=55,gtol=1e-13,ftol=1e-15))
    f,g=cost(r.x)
    say(r.message,cnt,'error',la.norm(g),'lower',L-la.norm(g))
    np.savez('exchange_%d.npz'%round(1e6*L),y=proj(r.x),L=L,r=g)
if __name__=='__main__':solve(float(sys.argv[1]),int(sys.argv[2]),*sys.argv[3:])
