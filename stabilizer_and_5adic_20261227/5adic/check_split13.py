"""Nonzero minors over the four requested residue characteristics, order 13.
Needs python-flint for arithmetic in explicitly checked extensions.
"""
import sys
from itertools import product
from flint import fq_default_ctx
from order13 import G,plus,minus,reps,tr,is13,dot
if not __debug__:raise RuntimeError('assertions required')
def reduced(M,n,F):
    P={};D=F(1);ids=[]
    for r,row in enumerate(M):
        v=list(row)
        for j,u in P.items():
            k=v[j]
            if k!=0:v=[x-k*y for x,y in zip(v,u)]
        j=next((i for i,x in enumerate(v) if x!=0),None)
        if j is None:continue
        D*=v[j]*(-1)**sum(i>j for i in P)
        P[j]=[x/v[j] for x in v]
        ids.append(r)
        if len(P)==n:break
    return P,ids,D
def kernel(A,F):
    P,_,_=reduced(A,25,F)
    out=[]
    for j in range(25):
        if j in P:continue
        y=[F(0)]*25;y[j]=F(1)
        for i in reversed(P):y[i]=-sum(a*b for a,b in zip(P[i],y))
        assert all(sum(a*b for a,b in zip(row,y))==0 for row in A)
        out.append(y)
    return out
def rows(X,Y,F):
    d=len(X);r=1 if d==1 else 3
    def quad(L,i,j):
        if d==1:return [L[0][i]*L[0][j]]
        a,b=L
        return [a[i]*a[j],a[i]*b[j]+a[j]*b[i],b[i]*b[j]]
    def B(L,u):return [quad(L,i,j) for i,j in zip(plus[u],minus[u])]
    BX={u:tr(B(X,u)) for u in reps};BY={u:tr(B(Y,u)) for u in reps}
    N=[[sum(a*b for a,b in zip(x,y)) for y in Y] for x in X]
    n2=[F(0)]*(r*r)
    for i,j,k,l in product(range(d),repeat=4):
        z=(i+k)*r+j+l;n2[z]=n2[z]+N[i][j]*N[k][l]
    h=1 if d==1 else 5
    for u,v in product(reps,repeat=2):
        c=[26*sum(i*j for i,j in zip(a,b)) for a in BX[u] for b in BY[v]]
        if u==v:c=[a-(1+(u==0))*b for a,b in zip(c,n2)]
        for a,b in product(range(r),repeat=2):
            z=[F(0)]*(h*h)
            for i,j in product(range(r),repeat=2):z[h*(i+a)+j+b]=c[i*r+j]
            yield z
def run(p,tamper):
    d=next(i for i in range(1,13) if pow(p,i,13)==1)
    F=fq_default_ctx(p,d,'t')
    a=F.gen()
    xi=next(b for j in range(1,p) if (b:=(a+j)**((p**d-1)//13))!=1)
    w=F(next(j for j in range(2,p) if pow(j,5,p)==1))
    assert w**5==1 and w!=1 and xi**13==1 and xi!=1
    assert is13((0,1,3))
    U=[[w**((dot(x,y)-3*(2*y[0]*y[1]+3*y[1]*y[1]))%5)/F(5) for x in G] for y in G]
    l0=-sum(U[i][i] for i in range(25))
    assert l0!=0
    print('characteristic',p,'extension',d,'omega',w,'generator relation',F.modulus(),'xi',xi,flush=True)
    covered=set();tested=0;dimension=0
    for k in range(13):
        if k in covered:continue
        orbit=sorted(set(k*pow(p,j,13)%13 for j in range(d)))
        assert not covered.intersection(orbit)
        covered.update(orbit)
        l=l0*xi**k
        A=[[x-l*int(i==j) for j,x in enumerate(row)] for i,row in enumerate(U)]
        X=kernel(A,F);Y=kernel(tr(A),F)
        assert len(X)==len(Y)==(1 if k==0 else 2)
        dimension+=len(X)*len(orbit)
        h=1 if k==0 else 25
        P,sel,det=reduced(rows(X,Y,F),h,F)
        assert len(P)==h and det!=0
        print('  orbit',orbit,'dimension',len(X),'rank',h,'det',list(map(int,det.to_list())),flush=True)
        if tamper and k!=0:
            keep=set(sel)
            Q=[z for j,z in enumerate(rows(X,Y,F)) if j in keep]
            assert len(Q)==25
            Q[-1]=Q[0]
            assert len(reduced(Q,25,F)[0])<25
            tested+=1
    assert covered==set(range(13)) and dimension==25
    if tamper:
        assert tested==12//d and not is13((0,1,0))
        print('  REJECT duplicated minor rows',tested,'and invalid shear',flush=True)
if __name__=='__main__':
    for p in (11,31,41,61):run(p,'--tamper' in sys.argv)
    print('PASS all paired order-13 residue checks')

