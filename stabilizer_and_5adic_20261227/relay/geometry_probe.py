from base_conflict11 import *
from itertools import combinations
def allpairs():
    levels={}
    for s in product(range(5),repeat=5):
        m=max(s)+1
        if m==1 or len(set(s))!=m:continue
        zeros=[]
        for z in combinations(range(1,5),m-1):
            zeros.append(tuple(w-u for u,w in zip((0,)+z,z+(5,))))
        levels[s]=zeros
    for x,y in product(levels,repeat=2):
        if not partial(x,y):continue
        for l,r in product(levels[x],levels[y]):yield x,y,l,r
def fast_shapes(x,y,l,r):
    upper=[4]*5
    constr=[]
    for d,z,w in [(1,x,l),(2,y,r)]:
        for i in range(5):
            j=(i+d)%5
            bound=w[z[i]]
            upper[i]=min(upper[i],bound);upper[j]=min(upper[j],bound)
            constr.append((i,j,bound+1))
    for s in product(*(range(1,i+1) for i in upper)):
        if all(s[i]+s[j]<=h for i,j,h in constr):yield s
if __name__=='__main__':
    cnt=cnt2=cnt3=0
    bad=[]
    bad2=[]
    for z in allpairs():
        cnt+=1
        if not conf(*z):
            bad.append(z)
        for s in fast_shapes(*z):
            cnt2+=1
            if not double_conflict(s,*z):
                bad2.append((s,z))
    print(cnt,cnt2,len(bad),len(bad2),bad[:3],bad2[:8])
    print(Counter((max(s),sum(s)) for s,z in bad2))
