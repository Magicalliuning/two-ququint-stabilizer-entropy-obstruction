from direct_level11 import *
def sparse(z,d):
    # For X_i either outgoing edge not maximal or incoming edge not minimal;
    # for Y_i the opposite condition. Encode X_i and Y_i by 2*i and 2*i+1.
    big=set()
    for i in range(5):
        if z[i]==max(z) and z[(i-d)%5]==0:big.add(2*i)
        if z[i]==0 and z[(i-d)%5]==max(z):big.add(2*i+1)
    return big
def small(z,n,d):
    ls=[]
    for i in range(5):
        j=(i+d)%5
        m=sum(n[:z[i]+1])
        w=sum(n[z[i]:])
        if m<=2:ls.append(({2*i,2*j+1},m))
        if w<=2:ls.append(({2*i+1,2*j},w))
    return ls
def conf(x,y,l,r):
    for z,n,d,zz,dd in [(x,l,1,y,2),(y,r,2,x,1)]:
        big=sparse(zz,dd)
        for pts,num in small(z,n,d):
            if len(pts & big)<3-num:return True
    return False
if __name__=='__main__':
    for t in traces():
        L,R=levels(t,1),levels(t,2)
        keys=[(x,y,L[x],R[y]) for x,y in product(L,R) if partial(x,y)]
        bad=[z for z in keys if not conf(*z)]
        print(t,len(keys),len(bad),bad[:3])
