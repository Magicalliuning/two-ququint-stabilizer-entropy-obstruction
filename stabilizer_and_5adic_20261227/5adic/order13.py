#!/usr/bin/env python3
"""Exact finite-field minors for all eigenspaces of one order-13 Clifford.
No dependencies. No complex conjugation or square-root choice in reductions.
"""
from itertools import product
from functools import lru_cache
import json,sys
if not __debug__: raise RuntimeError("assertions required")
G=list(product(range(5),repeat=2))
idx={g:i for i,g in enumerate(G)}
def add(x,y,t=1):return ((x[0]+t*y[0])%5,(x[1]+t*y[1])%5)
plus=[[idx[add(x,u)] for x in G] for u in G]
minus=[[idx[add(x,u,-1)] for x in G] for u in G]
neg=[idx[add((0,0),x,-1)] for x in G]
reps=[i for i in range(25) if i<=neg[i]]
def dot(x,y): return (x[0]*y[0]+x[1]*y[1])%5
def shift(z,S):
    u,v=z; a,b,c=S
    return (add((0,0),v,-1), add(u,(a*v[0]+b*v[1],b*v[0]+c*v[1])))
def is13(S):
    for w in [((1,0),(0,0)),((0,1),(0,0)),((0,0),(1,0)),((0,0),(0,1))]:
        r=w
        for _ in range(13): r=shift(r,S)
        if r!=w:return False
    return True

def tr(A):return list(map(list,zip(*A)))
def kernel(rows,n,p):
    piv={}
    for row in rows:
        r=[t%p for t in row]
        for k,b in piv.items():
            if r[k]:r=[(x-r[k]*y)%p for x,y in zip(r,b)]
        j=next((i for i,x in enumerate(r) if x),None)
        if j is not None:
            c=pow(r[j],-1,p)
            piv[j]=[x*c%p for x in r]
    sol=[]
    for i in range(n):
        if i in piv:continue
        x=[0]*n;x[i]=1
        for j in reversed(piv):x[j]=-sum(a*b for a,b in zip(piv[j],x))%p
        assert all(sum(a*b for a,b in zip(r,x))%p==0 for r in rows)
        sol.append(x)
    return sol
def minors(rows,p):
    piv={};ids=[]; det=1; sign=1
    for k,row in enumerate(rows):
        r=[t%p for t in row]
        for j,b in piv.items():
            if r[j]:r=[(x-r[j]*y)%p for x,y in zip(r,b)]
        j=next((i for i,x in enumerate(r) if x),None)
        if j is None: continue
        det=det*r[j]%p
        sign*=(-1)**sum(i>j for i in piv)
        c=pow(r[j],-1,p);piv[j]=[x*c%p for x in r];ids.append(k)
        if len(ids)==len(row):return (ids,det*sign%p)
    return (ids,0)
def power_root(m,p):
    return next(i for i in range(2,p) if pow(i,m,p)==1)
def basis(S,p,w,t):
    U=[]
    for y in G:
        a,b,c=S
        q=a*y[0]**2+2*b*y[0]*y[1]+c*y[1]**2
        U.append([pow(w,(dot(x,y)-3*q)%5,p)*pow(5,-1,p)%p for x in G])
    trace=sum(U[i][i] for i in range(25))%p
    A=[[(z+trace*t*(i==j))%p for j,z in enumerate(row)] for i,row in enumerate(U)]
    R=kernel(A,25,p);L=kernel(tr(A),25,p)
    assert trace and len(R)==len(L)==(1 if t==1 else 2)
    return R,L,trace
def square(a,b):
    return [a[i]*b[j]+(i!=j)*a[j]*b[i] for i in range(len(a)) for j in range(i,len(a))]
def table(R,p):
    A=tr(R)
    return [[square(A[i],A[j]) for i,j in zip(plus[u],minus[u])] for u in reps]
def cross(X,Y,p):
    return [sum(i*j for i,j in zip(a,b))%p for a in tr(X) for b in tr(Y)]
def equations(R,L,p):
    X,Y=table(R,p),table(L,p)
    N=[sum(x*y for x,y in zip(a,b))%p for a in R for b in L]
    n=len(R)
    f=[0]*((n*(n+1)//2)**2)
    for i,j,k,l in product(range(n),repeat=4):
        f[(i+k)*(2*n-1)+(j+l)]+=N[i*n+j]*N[k*n+l]
    rows=[]
    for i,x in enumerate(X):
        for j,y in enumerate(Y):
            d=int(i==j)*(1+(i==0))
            rows.append([(26*a-d*b)%p for a,b in zip(cross(x,y,p),f)])
    return rows
def multiply(rows,n):
    if n==1: return rows
    assert n==2
    out=[]
    for row in rows:
        for a,b in product(range(3),repeat=2):
            v=[0]*25
            for i,j in product(range(3),repeat=2):
                v[(i+a)*5+j+b]=row[3*i+j]
            out.append(v)
    return out
def produce(p=131,desc=None,display=False):
    assert p%65==1 and p>2 and all(p%i for i in range(2,int(p**.5)+1))
    S=next(S for S in product(range(5),repeat=3) if is13(S))
    w,t=power_root(5,p),power_root(13,p)
    out=dict(S=list(S),p=p,omega=w,xi=t,blocks=[])
    for k in range(13):
        R,L,trace=basis(S,p,w,pow(t,k,p))
        rows=multiply(equations(R,L,p),len(R))
        if desc is None: ids,det=minors(rows,p)
        else:
            ids=desc['blocks'][k]['row_ids']
            assert len(ids)==len(rows[0]) and all(0<=i<len(rows) for i in ids)
            _,det=minors([rows[i] for i in ids],p)
        if display:print('k=%2d eigendim=%d rank=%2d/%d det=%d'%(k,len(R),len(ids),len(rows[0]),det))
        assert det!=0
        out['blocks'].append(dict(k=k,row_ids=ids,det=det))
    out['trace']=trace
    if desc is not None:assert out==desc
    return out
if __name__=='__main__':
    if '--verify' in sys.argv:
        with open('order13_minors.json') as f: data=json.load(f)
        produce(desc=data,display=True)
        for key in ('det','row_ids','omega','xi','trace'):
            m=json.loads(json.dumps(data))
            if key=='det': m['blocks'][3][key]+=1
            elif key=='row_ids':m['blocks'][1][key][0]=m['blocks'][1][key][1]
            else:m[key]+=1
            try:produce(desc=m)
            except AssertionError:print('REJECTED change',key)
            else:raise ArithmeticError(key)
        print('PASS')
    else:
        p=int(sys.argv[1]) if len(sys.argv)>1 else 131
        out=produce(p,display=True)
        print({k:v for k,v in out.items() if k!='blocks'})
        with open('order13_minors.json','w') as f:json.dump(out,f,indent=2)
