"""Exact parity-restricted polynomial checker. Only integer and Fraction operations."""
from check4 import purity,weights,gram,V
from collections import Counter
from fractions import Fraction
import sys,gzip,json
if not __debug__:raise RuntimeError('assertions required')
def fold(mode):
    def rep(x,y):
        if mode=='even':return min((x%5,y%5),(-x%5,-y%5))
        assert mode=='half'
        return min((x%5,y%5),(-x%5,y%5))
    R=sorted(set(rep(*p) for p in V))
    m={x:(R.index(rep(*x)),1) for x in V}
    s=[sum(j==h for j,v in m.values()) for h in range(len(R))]
    if mode=='even':
        gen=[lambda x,y:(y,x),lambda x,y:(x+y,y),lambda x,y:(2*x,y)]
    else:
        gen=[lambda x,y:(2*x,y),lambda x,y:(x,2*y),lambda x,y:(x,y+1)]
    maps=[[R.index(rep(*f(*p))) for p in R] for f in gen]
    for h in maps:
        assert sorted(h)==list(range(len(R))) and all(s[i]==s[h[i]] for i in range(len(R)))
    return m,s,maps
def positive(counter,W,shift,extra=None):
    # Integer residual times group order 40, its graph splits into small blocks.
    # Exact Bareiss elimination checks the Sylvester criterion without eigenvalues.
    C=counter.copy()
    V=set(W);adj={x:[] for x in V}
    for x in V:C[x,x]+=shift*W[x]
    if extra is not None:
        for x,a in extra.items():C[x,x]-=a
    for (x,y),a in C.items():
        assert C[y,x]==a
        if x!=y and a:adj[x].append(y)
    blocks=Counter()
    while V:
        R=[V.pop()]
        for x in R:
            for y in adj[x]:
                if y in V:R.append(y);V.remove(y)
        n=len(R);blocks[n]+=1
        M=[[C[x,y] for y in R] for x in R]
        if n>40:
            # Certified lower Schur complements. Each entry is rounded down;
            # subtract the remaining order on each diagonal to dominate the
            # symmetric off-diagonal errors. Only upper triangles are read.
            for i in range(n):
                d=M[i][i]
                if d<=0:return False
                for j in range(i+1,n):
                    u=M[i][j]
                    for k in range(j,n):
                        M[j][k]-=(u*M[i][k]+d-1)//d
                    M[j][j]-=(n-i-1)
            continue
        old=1
        for i in range(n):
            d=M[i][i]
            if d<=0:return False
            for j in range(i+1,n):
                for k in range(j,n):
                    v,r=divmod(d*M[j][k]-M[i][j]*M[i][k],old)
                    assert not r
                    M[j][k]=v
            old=d
    print('strict integer Schur test, block sizes',dict(sorted(blocks.items())),flush=True)
    return True
def average(P,G,W,maps,scale,target,restricted=False):
    H=Counter();extra={}
    # Orbits on monomial pairs rather than approximate representation bases.
    rem=P.keys()|G.keys()|{(x,x) for x in W}
    gens=[{m:tuple(sorted(h[j] for j in m)) for m in W} for h in maps]
    stats=Counter();cover=0;r=0;changed=False
    while rem:
        x,y=next(iter(rem))
        seen={(x,y)};q=[(x,y)]
        for a,b in q:
            for h in gens:
                v=(h[a],h[b])
                if v not in seen:
                    seen.add(v);q.append(v)
        rem.difference_update(seen)
        d=len(q)
        assert all(W[a]==W[x] and W[b]==W[y] for a,b in q)
        # Average the residual polynomial and use all coordinates in this orbit.
        A=sum(P[l]*scale-G[l] for l in q)*10**6
        B=(d*W[x]*scale if x==y else 0)
        R=A-target*B
        if restricted:
            assert 40%d==0
            for i,j in q:H[i,j]=R*(40//d)
            if x==y and not extra:
                extra={i:10**6*scale*W[x]*(40//d) for i,j in q}
        denom=d*W[x]*W[y]
        stats[0,denom]+=R*R
        stats[1,denom]+=(R-1000*B)**2
        if not changed and x==y:
            pert=R-(10**6)*scale*W[x]
            changed=True
        else:
            pert=R
        stats[2,denom]+=pert*pert
        r+=1;cover+=d
    assert changed
    v=[sum(Fraction(a,m*(scale*10**6)**2) for (l,m),a in stats.items() if l==i) for i in range(3)]
    return v,r,cover,H,extra
def verify(which,L,t,loss):
    with gzip.open('parity_%s_%s.json.gz'%(which,L),'rt') as f:
        d=json.load(f)
    coord,s,g=fold(which)
    D=2**40
    assert (d['label'],d['t'],d['L'],d['D'],d['n'])==(which,t,L,D,len(s))
    assert all(type(d[k]) is int for k in ('t','L','D','n'))
    W=weights(s,t)
    G=Counter();ns=0
    for count,rows in d['squares']:
        assert type(count) is int and count>0
        q,k=gram([rows],len(s),t)
        G.update({a:b*count for a,b in q.items()})
        ns+=k
    print('sector',which,'N',len(s),'t',t,'squares',ns,'monomials',len(W),flush=True)
    P=purity(coord,s,t)
    (x,y,z),r,n,H,extra=average(P,G,W,g,D**2,L,which=='half')
    print('orbit count',r,'covered entries',n,'exact squared residual',x,flush=True)
    if which=='half':
        assert positive(H,W,loss*40*D**2)
    else:assert x<Fraction(loss,10**6)**2
    print('PASS strict P >',Fraction(L-loss,10**6))
    if '--tamper' in sys.argv:
        if which=='half':
            assert not positive(H,W,(loss-1000)*40*D**2)
            assert not positive(H,W,loss*40*D**2,extra)
        else:assert y>Fraction(1,10**8) and z>Fraction(1,10**8)
        print('REJECT target+1/1000 and extra monomial square')
if __name__=='__main__':
    args=[x for x in sys.argv[1:] if x!='--tamper']
    if args:
        verify(args[0],*map(int,args[1:]))
    else:
        verify('even',78550,5,5)
        verify('half',77100,4,39)
