from itertools import product
from collections import Counter
import numpy as np
p=5
ij=sorted(product(range(5),repeat=2),key=lambda x:(sum(x),x))
def poly(f):
    a=np.zeros((5,5),dtype=np.int64)
    for i,j in f:a[i,j]=f[i,j]%5
    return a
def mul(A,B):
    z=np.zeros((5,5),np.int64)
    for i,j in zip(*np.nonzero(A)):
        z[i:,j:]+=A[i,j]*B[:5-i,:5-j]
    return z%5
def grad(A):
    X=np.zeros((5,5),np.int64); X[:-1]=np.arange(1,5)[:,None]*A[1:]
    Y=np.zeros((5,5),np.int64); Y[:,:-1]=np.arange(1,5)*A[:,1:]
    return (X%5,Y%5)
def gauss(M):
    M=M%5; pivots=[];u=0
    for i in range(M.shape[1]):
        nonzero=np.where(M[u:,i]!=0)[0]
        if len(nonzero)==0:continue
        k=u+nonzero[0]
        M[[k,u]]=M[[u,k]]
        M[u]=(M[u]*pow(int(M[u,i]),-1,5))%5
        w=M[:,i].copy();w[u]=0
        M=(M-w[:,None]*M[u])%5
        pivots.append(i);u+=1
    sol=[]
    for i in range(M.shape[1]):
        if i in pivots:continue
        x=np.zeros(M.shape[1],np.int64);x[i]=1
        x[pivots]=-M[:u,i]%5;sol.append(x)
    return np.array(sol)
def allowed(u,v,w,d,s=3):
    P=poly({(0,0):1,(1,0):u,(0,1):v,(1,1):w})
    cols=[z for z in ij if sum(z)>=s]
    M=[]
    for i,j in cols:
        h=poly({(i,j):1})
        F=[mul(l,P) for l in grad(h)]
        M.append([a[k] for a in F for k in ij if sum(k)>d])
    sol=gauss(np.array(M).T)
    return [(poly(dict(zip(cols,g))),{k:int(t) for k,t in zip(cols,g) if t}) for g in sol]
if __name__=='__main__':
 for u,v,w in [(0,0,1),(1,0,1),(1,1,1),(1,1,2),(1,1,3),(1,1,4)]:
    print(u,v,w)
    for d in range(2,6):
        s=allowed(u,v,w,d)
        print(d,len(s),[x[1] for x in s] if d<=4 else '')

