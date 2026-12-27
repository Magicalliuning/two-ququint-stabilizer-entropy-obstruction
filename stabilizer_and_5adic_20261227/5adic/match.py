"""Recover cubic rays from the numerical survey, certify proximity of stored
binary vectors using Acb, and polish their dephased coordinates by Newton.
The symmetry assumption is unnecessary for the local purity bound."""
import sys,csv
from collections import Counter
from functools import lru_cache
import numpy as np
from flint import ctx,acb,arb
from sweep import P,Y,J,idx,D,unitary,original
import cubic5 as cubic
if not __debug__:raise RuntimeError('assertions required')
ctx.dps=115
roots=[(acb(0,2*k)*arb.pi()/5).exp() for k in range(5)]
points=[tuple(map(int,y)) for y in Y]
def cv(z):
    def q(x):
        n,d=float(x).as_integer_ratio()
        return arb(n)/d
    return acb(q(z.real),q(z.imag))
def affine(x,y):
    return (x[0]+int(y[0]))%5,(x[1]+int(y[1]))%5
def phase(t,x):
    u,v,a,b=map(int,t)
    return roots[(a*(x[0]+3*u)+b*(x[1]+3*v))%5]
def position(x):
    return x[0]+5*x[1]
def chart(z):
    a=abs((D@z)@z.conj())
    # The identity joins the 24 nontrivial vanishing displacement labels.
    L=P[(a<1e-5)|(np.arange(625)==0)]
    assert len(L)==25 and not (L@J@L.T%5).any()
    b=L[1]
    c=next(x for x in L[2:] if idx(x) not in idx(b*np.arange(5)[:,None]))
    C=np.array([b,c]).T
    pairs=P@J@C%5
    p=P[np.all(pairs==[1,0],axis=1)][0]
    q=P[np.all(pairs==[0,1],axis=1)&(P@J@p%5==0)][0]
    F=np.array([p,q,b,c]).T.copy()
    assert not ((F.T@J@F-J)%5).any()
    j=int(np.argmax(np.diag(D[idx(L)].sum(axis=0)).real))
    return F,j
@lru_cache(None)
def columns(key,j):
    F=P[list(key)].T
    assert not ((F.T@J@F-J)%5).any()
    y=points[j]
    p=[acb(0) for _ in points]
    for t in Y@F[:,2:].T%5:
        p[position(affine(y,t))]+=phase(t,y)
    assert sum(abs(x)**2 for x in p)>0
    B=[]
    for t in Y@F[:,:2].T%5:
        row=[None]*25
        for x,v in zip(points,p):
            row[position(affine(x,t))]=(phase(t,x)*v).conjugate()
        B.append(row)
    return B
def inverse(x):
    A=np.column_stack((x%5,np.eye(5,dtype=int)))
    for j in range(5):
        i=next(i for i in range(j,5) if A[i,j])
        A[[i,j]]=A[[j,i]]
        A[j]=A[j]*pow(int(A[j,j]),-1,5)%5
        for i in range(5):
            if i!=j:A[i]=(A[i]-A[i,j]*A[j])%5
    assert np.array_equal(A[:,:5],np.eye(5))
    return A[:,5:]
W=np.arange(5)[:,None]**np.arange(5)
Winv=inverse(W)
allA,allB=[cubic.orbit(u) for u in [(1,0,1,0),(1,0,1,1)]]
@lru_cache(None)
def cubic_class(phi):
    ex=np.array(phi).reshape(5,5).T
    coeff=(Winv@ex@Winv.T)%5
    assert np.array_equal((W@coeff@W.T)%5,ex)
    assert all(not coeff[i,j] for i,j in points if i+j>3)
    F=tuple(int(coeff[3-j,j]) for j in range(4))
    assert cubic.good(F)
    t=cubic.signature(F)
    assert (t in allA) ^ (t in allB)
    return int(t in allB),F
def match(z,fault=0):
    F,j=chart(z);key=tuple(map(int,idx(F.T)))
    Z=list(map(cv,z));B=columns(key,j)
    t=[sum(v*x for v,x in zip(row,Z)) for row in B]
    q=[v/t[0] for v in t]
    phi=[]
    for i,x in enumerate(q):
        r=min(range(5),key=lambda j:float(abs(x-roots[j])))
        if i==1 and fault==1:r=(r+1)%5
        assert abs(x-roots[r])<arb('1e-5'),'phase mismatch'
        y=x
        for _ in range(5):y=(4*y+1/y**4)/5
        assert abs(y-roots[r])<arb('1e-90'),'Newton mismatch'
        phi.append(r)
    if fault==2:phi[2]=(phi[2]+1)%5
    d,h=cubic_class(tuple(phi))
    p=sum(x*roots[-r%5] for x,r in zip(q,phi))
    sine2=1-abs(p)**2/(25*sum(abs(x)**2 for x in q))
    assert sine2<arb('1e-12')
    return d,h,float(abs(sine2).upper().sqrt()),key,j,''.join(map(str,phi))
def main(tamper=False):
    A=np.load('sweep12_capture_near.npz',allow_pickle=False)
    B=np.load('sweep_more_best.npz',allow_pickle=False)
    counts=Counter();err=0
    with open('sweep12.tsv') as f:
        expected={'k%sb%se%s'%(x['class'],x['shift'],x['sector']) for x in
                  csv.DictReader(f,delimiter='\t') if float(x['P_direct'])<.07840000001}
    assert len(expected)==285 and set(A.files)==expected
    print('source','sector','orbit','cubic','sine_upper_approx','symplectic_columns','projector_col','exponents',sep='\t')
    for a,path in ((A,'small'),(B,'more')):
        for k,z in a.items():
            if original(z)[0]>.07840000001:continue
            d,h,e,key,j,g=match(z)
            print(path,k,d,''.join(map(str,h)),e,','.join(map(str,key)),j,g,sep='\t')
            err=max(err,e);counts[path,d]+=1
    assert sum(counts.values())==288
    print('PASS counts',dict(counts),'max sine (display only)',err,'all sine < 1e-6, Newton error < 1e-90',file=sys.stderr)
    if tamper:
        for j in (1,2):
            try:match(A[A.files[0]],j)
            except AssertionError:print('REJECT modified phase',j,file=sys.stderr)
            else:raise RuntimeError('tamper accepted')
if __name__=='__main__':main('--tamper' in sys.argv)
