from sector_sos import *
def data(kind,k):
    def act(p):
        x,y=p
        return 2*x%5,(2 if kind==0 else -1)*y%5
    seen=set();orbs=[]
    for a in product(range(5),repeat=2):
        if a in seen:continue
        p=a;T=[]
        while p not in seen:
            seen.add(p);T.append((p,1 if not k else (-1)**len(T)))
            p=act(p)
        if k and len(T)%2:continue
        orbs.append(T)
    U=np.zeros((25,len(orbs)),complex)
    for j,v in enumerate(orbs):
        for (x,y),s in v:U[x+5*y,j]=s/np.sqrt(len(v))
    energy=None if kind==0 else np.array([T[0][0][1]**2%5 for T in orbs])
    return U,orbs,energy
def task(kind,k,t):
    U,_,energy=data(kind,k)
    return prepare(U,t,energy)
if __name__=='__main__':
    kind,k,t,it=map(int,sys.argv[1:5])
    fit(*task(kind,k,t),.079,it,'ord4_%d%d_t%d.npz'%(kind,k,t))
