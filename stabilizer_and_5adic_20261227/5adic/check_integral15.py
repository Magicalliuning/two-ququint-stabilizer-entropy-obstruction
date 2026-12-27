if not __debug__: raise RuntimeError('run without -O')
"""Construct and check independent F5 quadratic multipliers for integral rank 15.
All coefficients are formal. No external certificate or reference directory is read.
"""
import argparse, gzip, json, time
from math import comb
from itertools import product,combinations_with_replacement
from flint import nmod_mat
import numpy as np
from check_adic5 import ring,poly,Poly

V=list(product(range(5),repeat=2))
T=[(x,y) for x,y in V if (x,y)<(-x%5,-y%5)]
D=[(1,0),(0,1),(1,1)]
N=14
def monoms(deg):
    return [tuple(t.count(i) for i in range(N))
            for t in combinations_with_replacement(range(-1,N),deg)]
M2,M4=monoms(2),monoms(4)
IX4={x:i for i,x in enumerate(M4)}
def group_coeff(A,u):
    x,y=u; d={}
    for (i,j,*v),r in A.items():
        m=(i-x)*3%5;n=(j-y)*3%5
        s=tuple(v)
        d[s]=(d.get(s,0)+r*comb(i,m)*comb(j,n)*(-1)**(m+n)*pow(3,i+j,5))%5
    return Poly({(0,0)+v:r for v,r in d.items() if r})
def unit_h(A,f,X,Y):
    cols=[X**a*Y**b for a,b in V if (a+b)%2==0]
    mat=[[p.at(i,j) for p in [A*u for u in cols]+[f]] for i,j in V]
    rowform,_=nmod_mat(mat,5).rref()
    h=poly(0)
    for row in rowform.tolist():
        if not any(row):continue
        i=next(i for i,x in enumerate(row) if x)
        assert i<len(cols)
        h+=int(row[-1])*cols[i]
    assert h.at(0,0) and A*h==f
    return h
def build(d,tamper=False):
    X,Y,r,q,*z=ring(2,N);one=poly(1)
    xg=1+X+3*X**2+3*X**4;yg=1+Y+3*Y**2+3*Y**4
    basis={(i,j):xg**i*yg**j for i,j in V}
    for u in V:
        for v in V:
            assert group_coeff(basis[u],v)==poly(int(u==v))
    b=(1,-1,-1,-1,-1) if d==1 else (1,1,-1,-1,1)
    sign={(i,j):(1+b[i]*j**2-j**4)%5 for i,j in V}
    f=sum((sign[u]*basis[u] for u in V),poly(0))
    assert f.at(4,0)==1 and (-f.at(0,2)*d)%5==1
    A=-Y**2+d*X**4; h=unit_h(A,f,X,Y)
    annih=[Y**4+d*X**4*Y**2,X**2*Y**4,X**4*Y**4,X**3*Y**3,X*Y**3]
    assert all(not(A*v) for v in annih)
    assert all(not(v*w) for v in annih for w in annih)
    even=[(i,j) for i,j in V if (i+j)%2==0]
    rank=nmod_mat([[(A*X**i*Y**j).at(a,b) for i,j in even] for a,b in even],5).rank()
    assert rank==len(even)-5
    assert nmod_mat([[v.at(i,j) for i,j in even] for v in annih],5).rank()==5
    P=X**2+r*X**4
    M=q*(X-2*r*X**3)*Y**3
    H=h*(1+M)
    hi=pow(h.at(0,0),-1,5)*h**4
    assert hi*h==one and A*H==f
    out=[]
    for a,c in D:
        def diff(U):return a*(1+3*X**2+3*X**4)*U.diff(0)+c*(1+3*Y**2+3*Y**4)*U.diff(1)
        for (i,j),v in basis.items():assert diff(v)==((i*a+j*c)%5)*v
        E=sum((w*((a*i+c*j)%5)*(basis[i,j]+basis[-i%5,-j%5]) for w,(i,j) in zip(z,T)),poly(0))
        assert not (M*diff(M))
        S=Y*diff(P)-P*diff(Y)
        Z=diff(Y)**2-Y*diff(diff(Y))+d*(P*diff(diff(P))-diff(P)**2)
        g=2*H*S+f*E
        Q=2*H*Z+4*d*H*S*E+f*(diff(hi*diff(h)+diff(M))+d*E**2)
        for u in [(0,0)]+T:
            expr=group_coeff(Q,u)-d*sign[u]*group_coeff(g,u)**2
            assert all(i==j==0 and sum(v)<=2 for (i,j,*v) in expr)
            out.append({tuple(v):r for (i,j,*v),r in expr.items()})
    assert len(out)==39
    return out
def solve(rows):
    M=np.zeros((len(M4),len(rows)*len(M2)+1),dtype=np.int8)
    for i,row in enumerate(rows):
        for j,v in enumerate(M2):
            for u,r in row.items(): M[IX4[tuple(a+b for a,b in zip(u,v))],i*len(M2)+j]=r
    M[0,-1]=1
    print('solving',M.shape,flush=True)
    rr,rank=nmod_mat(M.tolist(),5).rref()
    print('rank',rank,flush=True)
    sol=[0]*(M.shape[1]-1)
    for i in range(rank):
        if int(rr[i,M.shape[1]-1]):
            j=next(j for j in range(M.shape[1]) if int(rr[i,j]))
            assert j<len(sol)
            sol[j]=int(rr[i,M.shape[1]-1])
    return [''.join(map(str,sol[i*len(M2):(i+1)*len(M2)])) for i in range(len(rows))]
def combine(rows,x):
    assert len(rows)==len(x)==39
    assert all(len(a)==120 and all(r in '01234' for r in a) for a in x)
    sums={}
    for row,a in zip(rows,x):
        for v,r in zip(M2,map(int,a)):
            if r:
                for u,p in row.items():
                    k=tuple(i+j for i,j in zip(u,v))
                    sums[k]=(sums.get(k,0)+r*p)%5
    return {k:p for k,p in sums.items() if p}
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--build',action='store_true');ap.add_argument('--tamper',action='store_true')
    args=ap.parse_args()
    filename='integral15.json.gz'
    def _load_strict(path):
        def _no_dup(pairs):
            d={}
            for k,v in pairs:
                if k in d: raise ValueError(f'duplicate JSON key: {k!r}')
                d[k]=v
            return d
        def _no_float(s): raise ValueError(f'unexpected JSON float: {s!r}')
        def _no_const(s): raise ValueError(f'unexpected JSON constant: {s!r}')
        def _no_bool(obj):
            if isinstance(obj,bool): raise ValueError('unexpected JSON bool')
            if isinstance(obj,dict):
                for v in obj.values(): _no_bool(v)
            elif isinstance(obj,list):
                for v in obj: _no_bool(v)
        with gzip.open(path,'rt',encoding='utf-8') as f:
            obj=json.loads(f.read(),object_pairs_hook=_no_dup,parse_float=_no_float,parse_constant=_no_const)
        _no_bool(obj)
        assert type(obj) is dict and all(type(k) is str and type(v) is list and all(type(s) is str for s in v) for k,v in obj.items())
        return obj
    data={} if args.build else _load_strict(filename)
    t=time.monotonic()
    target={(0,)*N:1}
    for d in (1,2):
        rows=build(d); print('d',d,'14 unknowns',len(rows),'equations',sum(map(len,rows)),'terms',flush=True)
        if args.build: data[str(d)]=solve(rows)
        cert=data[str(d)]
        assert combine(rows,cert)==target
        print('PASS independent multipliers for d',d,'sum=1 over F5, elapsed',round(time.monotonic()-t,2),flush=True)
        if args.tamper:
            j=next(i for i,a in enumerate(cert) if a[0]!='0' and rows[i].get((0,)*N,0))
            mod=list(cert);mod[j]='0'+mod[j][1:]
            assert combine(rows,mod)!=target
            bad=list(rows);bad[j]={}
            assert combine(bad,cert)!=target
            print('REJECT deleting one scalar weight and one equation',j)
    if args.build:
        with gzip.open(filename,'xt') as fu: json.dump(data,fu)
if __name__=='__main__':main()
