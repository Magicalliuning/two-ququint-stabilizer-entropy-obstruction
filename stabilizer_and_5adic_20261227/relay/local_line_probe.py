from itertools import product
from collections import Counter
def make(p):
    if p==3:
        # F81 = F3[w]/Phi5
        def digits(x):
            return [x%3,x//3%3,x//9%3,x//27%3]
        def plus(x,y):
            return sum((a+b)%3*3**j for j,(a,b) in enumerate(zip(digits(x),digits(y))))
        def times(x,y):
            a=[0]*5
            for j,t in enumerate(digits(x)):
                for k,u in enumerate(digits(y)):
                    a[(j+k)%5]+=t*u
            return sum((a[j]-a[4])%3*3**j for j in range(4))
        q=81
        root=3
    else:
        q=p
        plus=lambda x,y:(x+y)%p
        times=lambda x,y:x*y%p
        root=next(i for i in range(2,p) if pow(i,5,p)==1)
    plus=[[plus(i,j) for j in range(q)] for i in range(q)]
    mul=[[times(i,j) for j in range(q)] for i in range(q)]
    def power(x,d):
        return 1 if not d else mul[x][power(x,d-1)]
    c=pow(26,-1,p)
    hset=[i for i in range(1,q) if p!=3 or power(i,10)==c]
    twin={i:next(j for j in hset if mul[i][j]==c) for i in hset}
    w=[power(root,i) for i in range(5)]
    denom=pow(5,-1,p)
    def inv(h):
        out=[]
        for j in range(5):
            x=0
            for a,z in enumerate(h):
                x=plus[x][mul[z][w[-a*j%5]]]
            out.append(mul[x][denom])
        return tuple(out)
    return plus,mul,hset,twin,w,inv
if __name__=='__main__':
    for p in (3,11,31,41):
        plus,mul,hset,twin,w,inv=make(p)
        outcomes=Counter()
        hist=Counter()
        for a,b in product(hset,repeat=2):
            v=inv((1,a,b,twin[b],twin[a]))
            outcomes[tuple(sorted(v))]+=1
            hist.update(v)
        print(p,len(outcomes),hist,Counter(x.count(0) for x in outcomes))
        if p in (3,11):print(outcomes)
        if p not in (3,11): continue
        tab=Counter()
        for v in product(hset,repeat=4):
            h=(hset[0],)+v
            g=[twin[h[-i%5]] for i in range(5)]
            A=inv(h);B=inv(g)
            tab[tuple(mul[a][b] for a,b in zip(A,B))]+=1
        print('profile',len(tab),Counter(tab.values()),Counter(v.count(0) for v in tab),sorted({x for v in tab for x in v}))
