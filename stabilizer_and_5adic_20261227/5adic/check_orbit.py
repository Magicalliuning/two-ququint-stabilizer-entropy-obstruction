"""Exact cardinalities, incidences and full overlap distributions for ORBIT.md.
All amplitudes evaluated as integer sums of fifth roots. Uses NumPy integer arrays.
"""
from itertools import product
from collections import Counter
from math import isqrt
import argparse
import numpy as np
from cubic5 import C,GL,V,good,val,signature,orbit
if not __debug__:raise RuntimeError('must enable assertions')
TOTAL=15625
def pmat(M,x):
    a,b,c,d=M;i,j=x
    return ((a*i+b*j)%5,(c*i+d*j)%5)
def group(d,tamper):
    f=(1,0,1,d)
    U=orbit(f)
    assert len(U)==(80,160)[d]
    nums=Counter();I=(1,0,0,1)
    for M in GL:
        for sign in (1,-1):
            if any((val(f,*pmat(M,x))-sign*val(f,*x))%5 for x in V):continue
            for t in V:
                perm=[V.index(tuple((a+b)%5 for a,b in zip(pmat(M,x),t))) for x in V]
                y=list(range(25))
                for j in range(1,151):
                    y=[perm[k] for k in y]
                    if y==list(range(25)) and sign**j==1:break
                else:raise RuntimeError('order')
                nums[sign,j]+=1
    n=156*len(U)*3125
    assert n*sum(nums.values())==11700000000
    assert nums[1,2]==(15,0)[d] and nums[-1,2]==(40,25)[d] and nums[1,3]==50
    assert nums[1,5]==24
    counts=[n*nums[k]//m for k,m in [((1,2),16250),((-1,2),487500),((1,3),8125000)]]
    assert counts==[[36000,3200,240],[0,4000,480]][d]
    print('PASS d',d,'rays',n,'stabilizer',dict(sorted(nums.items())),'incidences',counts,flush=True)
    if tamper:assert (n+1)*sum(nums.values())!=11700000000
    return U
def targets(U):
    F=[[],[]]
    for f in C:
        if good(f):
            u=signature(f)
            k=int(u not in U[0]);assert u in U[k]
            F[k].append(u)
    # Index r*5+v represents one of 5 phases at position r.
    Y=np.array(V,dtype=np.int32)
    x,y=Y.T
    M=np.array([x*x,x*y,y*y,x,y],np.int32)
    quad=np.array(list(product(range(5),repeat=5)),np.int32)@M%5
    assert len(np.unique(quad,axis=0))==3125
    layers=[]
    for g in F:
        t=(np.asarray(g,np.int32)[:,None,:]+quad[None,:,:])%5
        layers.append((t.reshape(-1,25)+5*np.arange(25,dtype=np.int32)).astype(np.uint8))
    return layers
def reps(d):
    # (Fourier rank r, multiplicity, x, y, quadratic phase).
    yield 0,1,(1,0,0,1),(0,0,0)
    for a,b in [(1,i) for i in range(5)]+[(0,1)]:
        B=next((a,i,b,j) for i,j in V if (a*j-b*i)%5)
        # The cubic translation subgroup cycles through all 5 possible x^2 terms.
        assert {(3*a*a*i+b*b*i+2*a*b*j+3*d*b*b*j)%5 for i,j in V}==set(range(5))
        yield 1,5,B,(0,0,0)
    cosets=[]
    subgroup={((3*i)%5,(2*j)%5,(i+3*d*j)%5) for i,j in V}
    assert len(subgroup)==25
    seen=set()
    for z in product(range(5),repeat=3):
        if z in seen:continue
        Q={tuple((a+b)%5 for a,b in zip(z,q)) for q in subgroup}
        assert not Q&seen
        seen.update(Q);cosets.append(z)
        yield 2,25,(1,0,0,1),z
    assert len(seen)==125 and len(cosets)==5
def first(d,r,B,q):
    a,b,c=q
    ar=np.zeros((25,5),dtype=np.int32)
    for k,(x,y) in enumerate(V):
        for u,v in V:
            if (r<2 and v!=y) or (r==0 and u!=x):continue
            i,j=pmat(B,(u,v))
            exp=val((1,0,1,d),i,j)-a*u*u-b*u*v-c*v*v
            if r:exp-=u*x
            if r==2:exp-=v*y
            ar[k,exp%5]+=1
    assert np.all(ar.sum(1)==5**r)
    return np.asarray([[ar[k,(h+t)%5] for h in range(5)] for k in range(25) for t in range(5)],np.int32)
def overlaps(bank,ary,r):
    # Each of the five counts is at most 625. Check exact cyclotomic norm and moments.
    def chunk(A):
        H=ary[A].sum(1,dtype=np.int32)
        assert np.all(H.sum(1)==25*5**r)
        p=[(H*np.roll(H,j,axis=1)).sum(1,dtype=np.int32) for j in (0,1,2)]
        # |sum H_j omega^j|^2 = p0-p2 + sigma(p1-p2)
        u=(p[0]-p[2])*(5**(2-r));v=(p[1]-p[2])*(5**(2-r))
        assert max(np.max(abs(u)),np.max(abs(v)))<=TOTAL*2
        return u.astype(np.int64)*100000+v
    enc=np.concatenate([chunk(bank[k:k+12500]) for k in range(0,len(bank),12500)])
    vals,counts=np.unique(enc,return_counts=True)
    out=Counter()
    for k,n in zip(vals,counts):
        a=(int(k)+50000)//100000
        out[a,int(k)-100000*a]=int(n)
    return out
def moments(H,count,r):
    assert sum(H.values())==count
    assert sum(n*u for (u,v),n in H.items())*25==count*TOTAL
    assert sum(n*v for (u,v),n in H.items())==0
    # For a fixed plane, averaging the quadratic and linear phases kills all
    # distinct unordered pairs; sum of squared probabilities is (50-5^(2-r))/625.
    a=sum(n*(u*u+v*v) for (u,v),n in H.items())
    b=sum(n*(2*u*v-v*v) for (u,v),n in H.items())
    assert b==0 and 625*625*a==count*TOTAL**2*(2*625-50+5**(2-r))
def sign(a,b):
    h=2*a-b
    if h==b==0:return 0
    return (1 if b>=0 or h*h>5*b*b else -1) if h>=0 else (1 if b>0 and h*h<5*b*b else -1)
def main(tamper):
    orbs=[group(j,tamper) for j in (0,1)]
    banks=targets(orbs)
    allcounts={}
    for d in (0,1):
        R=list(reps(d))
        assert len(R)==12 and sum(x[1] for x in R)==156
        for g,bank in enumerate(banks):
            H=Counter()
            for r,m,B,q in R:
                hist=overlaps(bank,first(d,r,B,q),r)
                moments(hist,len(bank),r)
                for key,n in hist.items():H[key]+=m*n
                if tamper and r==0:
                    H0=hist.copy()
                    k=next(iter(H0));H0[k]-=1;H0[k[0]+1,k[1]]+=1
                    try:moments(H0,len(bank),r)
                    except AssertionError:pass
                    else:raise RuntimeError('tamper accepted')
            assert H[TOTAL,0]==int(d==g)
            assert sum(H.values())==len(bank)*156
            allcounts[d,g]=H
            best=(-1,0)
            for i,j in H:
                if (i,j)==(TOTAL,0):continue
                assert sign(i,j)>=0 and sign(i-TOTAL,j)<0
                if sign(i-best[0],j-best[1])>0:best=(i,j)
            assert best==(6250,3125) and H[best]==(15,30)[g]
            assert sign(25*best[0]-16*TOTAL,25*best[1])<0
            if tamper:assert sign(2*best[0]-TOTAL,2*best[1])>0
            print('PASS overlaps',d,g,'values',len(H),'best-other',best,'/15625','multiplicity',H[best],flush=True)
    assert allcounts[0,1]==Counter({k:2*v for k,v in allcounts[1,0].items()})
    if tamper:print('REJECT wrong orbit sizes and corrupted overlaps via moment sums')
    print('ORBIT PASS')
    return allcounts
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--tamper',action='store_true');ap.add_argument('--write',action='store_true')
    a=ap.parse_args()
    data=main(a.tamper)
    lines=['source_d\ttarget_d\ta\tb\tmultiplicity']
    for (d,g),H in sorted(data.items()):
        lines+=['%d\t%d\t%d\t%d\t%d'%(d,g,x,y,v) for (x,y),v in sorted(H.items())]
    content='\n'.join(lines)+'\n'
    if a.write:open('orbit_table.tsv','w').write(content)
    else:assert open('orbit_table.tsv').read()==content
