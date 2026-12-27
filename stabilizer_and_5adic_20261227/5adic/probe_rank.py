import numpy as np
from scipy import optimize as opt
from numpy.linalg import norm,svd
from time import time
X=np.array([(i,j) for i in range(5) for j in range(5)])
def m(t):
    u=(X[:,None,:]+t*X)%5
    return u[:,:,0]*5+u[:,:,1]
A=m(1);B=m(-1)
U,V=A*25+B,B*25+A
inv=np.argsort(U.ravel())
def fun(z):
    z=z.ravel()
    q=np.vdot(z,z).real
    F=z[A]*z[B];G=F.conj().T@F; val=np.sum(np.abs(G)**2)/q**4
    grad=(8/q**4)*((F@G).ravel()[inv].reshape(25,25)@z.conj())-8*val*z/q
    return val,grad.reshape(5,5)
def cr(x):return np.ascontiguousarray(x).view(np.complex128)
def re(z):return np.ascontiguousarray(z.reshape(-1)).view(np.float64)
def rank(x,k=2):
    a,b=cr(x).reshape((2,5,k));z=a@b.T
    f,g=fun(z)
    return f,re(np.stack((g@b.conj(),g.T@a.conj())))
def audit(k=2):
    x=np.random.randn(20*k);f,g=rank(x,k);d=np.random.randn(len(g))
    assert abs((rank(x+1e-5*d,k)[0]-rank(x-1e-5*d,k)[0])/2e-5-d@g)<1e-8
def trials(k=2,num=40):
    audit(k)
    vals=[];y=1
    for i in range(num):
        x=np.random.randn(20*k)
        r=opt.minimize(rank,x,args=(k,),jac=True,method='L-BFGS-B',options=dict(maxcor=30,maxiter=400,gtol=1e-12,ftol=1e-15))
        vals.append(r.fun)
        if r.fun<y:
            a,b=cr(r.x).reshape((2,5,k));z=a@b.T;z/=norm(z)
            print(i,'min',r.fun,svd(z)[1],norm(r.jac),r.nit,flush=True)
            y=r.fun
            np.save('best_rank%d.npy'%k,z)
    print(np.unique(np.round(vals,9),return_counts=True))
if __name__=='__main__':
    np.random.seed(14)
    trials(2,100)
    trials(3,50)
