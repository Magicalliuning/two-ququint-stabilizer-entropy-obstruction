from check_odd7 import *
from collections import defaultdict
from itertools import combinations_with_replacement
from flint import nmod_mat
import sys
def times(B,build,r,unit):
    t=build(2*r.numerator)[0,0,0,4]
    if not t:return
    val={k:v for k,v in B.vals.items() if v and not v.is_constant() and v.total_degree()==1 and str(v).startswith('w')}
    gs={k:(k[0],k[1]-1,k[2]) for k in val}
    def add(*x):return tuple(map(sum,zip(*x)))
    def sub(x,y):return tuple(a-b for a,b in zip(x,y))
    ux=(0,*map(int,unit))
    z=(2*r.numerator,-2,4)
    wt={k:(k[0],k[1]+k[3]-2,k[2]+k[4]) for _,k in B.left}
    def choose(need,d,idx=0):
        a,b,c=need
        if a<0 or c<0 or b < -d:return
        if need==(0,0,0):yield ();return
        if d==0:return
        for i in range(idx,len(g)):
            k=g[i]
            if k[0]>a:break
            for tail in choose(sub(need,gs[k]),d-1,i):yield (k,)+tail
    g=sorted(val)
    for m in range(1,4):
        target=t*val[ux]**m
        z=add(z,gs[ux])
        for d in [1,2,3,4,5]:
            rows=[];tags=[]
            for f,k in B.left:
                for factors in choose(sub(z,wt[k]),d):
                    p=f
                    for l in factors:p=p*val[l]
                    tags.append((k,factors));rows.append(p)
            if not rows:continue
            mons=sorted({v for p in rows+[target] for v in p.monoms()})
            if len(mons)*len(rows)>500000:break
            ids={k:i for i,k in enumerate(mons)}
            mat=[[0]*(len(rows)+1) for _ in mons]
            for i,p in enumerate(rows+[target]):
                for a,b in p.terms():mat[ids[a]][i]=int(b)
            S,rank=nmod_mat(mat,5).rref()
            v=[0]*len(rows)
            for a in S.tolist()[:rank]:
                b=next(i for i,x in enumerate(a) if x)
                if b==len(rows):break
                v[b]=int(a[-1])
            else:
                assert sum(a*b for a,b in zip(v,rows))==target
                print('FOUND',r,m,d,[(a,*tag) for a,tag in zip(v,tags) if a],flush=True)
                return
    print('MISS',r,len(B.left),len(t),flush=True)
def search():
    for A in (2,3):
        for r in cases(7):
            if r>=A:continue
            lo=MID if r>2 else NEXT if r>F('3/2') else LOW
            B,b=run(7,r,lo,N=0,lead='late%d'%A)
            roots=['%d%d'%k for k,v in top(B).items() if v.total_degree()==1]
            if not roots:continue
            for units,zeros in ([(roots,[])] if len(roots)==1 else [(['20'],['41']),(['41'],['20']),(roots,[])]):
                try:
                    B,b=run(7,r,lo,lead='late%d'%A,units=['w0_'+s for s in units]+['w%d_00'%(A*r.denominator-r.numerator)],zeros=['w0_'+s for s in zeros])
                    times(B,b,r,units[0])
                except ValueError as err:
                    assert err.args[0][0]=='infeasible',err
if __name__=='__main__':search()
