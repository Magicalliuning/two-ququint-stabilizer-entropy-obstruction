"""<worker-node> exact SOS with cubic minors. No numerical representation bases used."""
from check_parity import average, positive
from check4 import V,purity,gram,weights
from itertools import combinations,product,permutations
from collections import Counter
import sys,gzip,json
from fractions import Fraction
if not __debug__:raise RuntimeError("run with assertions")
def sectors():
    pairs=sorted(set(tuple(sorted(x)) for x in V))
    pos={x:(pairs.index(tuple(sorted(x))),1) for x in V}
    sizes=[2-(x==y) for x,y in pairs]
    maps=[[pos[(a*x+b)%5,(a*y+b)%5][0] for x,y in pairs] for a,b in ((2,0),(1,1))]
    assert len(pairs)==15 and all(sorted(p)==list(range(15)) for p in maps)
    return pos,sizes,maps
def apply_minors(H,pos,w,coeff):
    # All ordered pairs of row/column triples and a free factor. Sum equals
    # N times the third elementary symmetric function of ZZ*.
    C=Counter()
    for r,c in product(combinations(range(5),3),repeat=2):
        D=Counter()
        for p in permutations(range(3)):
            s=(-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])
            h=tuple(sorted(pos[r[i],c[p[i]]][0] for i in range(3)))
            D[h]+=s
        for k,wt in enumerate(w):
            M=[(tuple(sorted(m+(k,))),v) for m,v in D.items() if v]
            for i,a in M:
                for j,b in M:C[i,j]+=wt*a*b
    assert C[(0,0,0,0),(0,0,0,0)]==0
    assert all(C[i,j]==C[j,i] for i,j in C)
    for x,y in C:H[x,y]+=coeff*C[x,y]
def proof(L,loss,k,flag):
    D=2**40;pos,w,maps=sectors()
    with gzip.open('exchange_%d.json.gz'%L,'rt') as f:o=json.load(f)
    assert (o['label'],o['D'],o['L'],o['t'],o['n'])==('exchange',D,L,4,15)
    assert all(type(o[h]) is int for h in ('D','t','n','L'))
    W=weights(w,4);G=Counter();n=0
    for mult,rows in o['squares']:
        assert type(mult) is int and mult>0
        R,sz=gram([rows],15,4)
        G.update({i:v*mult for i,v in R.items()});n+=sz
    P=purity(pos,w,4)
    vals,r,size,H,extra=average(P,G,W,maps,D**2,L,True)
    unit=40*D**2
    print('exchange: norm monomials',len(W),'squares',n,'averaged orbits',r,'entries',size,flush=True)
    if flag:
        assert not positive(H,W,unit*loss)
        print('REJECT omitting all 3x3 minors',flush=True)
    apply_minors(H,pos,w,k*unit*10**6)
    assert positive(H,W,unit*loss)
    print('PASS P +',k,'* e3 >',Fraction(L-loss,10**6),flush=True)
    if flag:
        assert not positive(H,W,unit*(loss-1000))
        assert not positive(H,W,unit*loss,extra)
        print('REJECT increased target and extra square')
if __name__=='__main__':proof(*map(int,sys.argv[1:4]),'--tamper' in sys.argv)
