from valuation_table11 import *
def partial(r,s):
    pair=[sorted([r[i],r[(i+1)%5]]) for i in range(5)]
    for i,j in product(range(5),repeat=2):
        a,b=pair[i];c,d=pair[j]
        if a<=c and b<=d and (s[i]>s[j] or (a+b<c+d and s[i]==s[j])):return False
    return True
def weak(t):
    l,r=levels(t,1),levels(t,2)
    for x,y in product(l,r):
        if partial(x,y) and partial(y,tuple(x[(i+4)%5] for i in range(5))):
            yield x,y,l[x],r[y]
def double_conflict(size,x,y,l,r):
    ks=[i for i in range(5) if size[i]==2]
    if max(size)>2:return False
    if len(ks)<=1:return True
    if len(ks)>2:return False
    for d,z,w in [(1,x,l),(2,y,r)]:
        for j,n in enumerate(w):
            if n!=2:continue
            forced={e for i in range(5) if z[i]==j for e in [i,(i+d)%5]}
            if set(ks)<=forced:return True
    return False
if __name__=='__main__':
    for t in traces():
        l,r=levels(t,1),levels(t,2)
        good=[(x,y,l[x],r[y]) for x,y in product(l,r) if partial(x,y)]
        good2=[(x,y,ll,rr) for x,y,ll,rr in good if partial(y,tuple(-x[(i+4)%5] for i in range(5)))]
        sh=[(z,s) for z in good2 for s in shapes(t,*z)]
        bad=[(z,s) for z,s in sh if not double_conflict(s,*z)]
        print(t,len(l),len(r),len(good),len(good2),len(sh),len(bad),bad[:2])
