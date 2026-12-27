from math import gcd
def times(x,y):
    return [sum(a*b for i,a in enumerate(x) for j,b in enumerate(y) if i+j==k)
            for k in range(len(x)+len(y)-1)]
def rem(x,g):
    a=x[:]
    while len(a)>=len(g):
        d=a[-1];n=len(a)-len(g)
        for j,w in enumerate(g):a[n+j]-=d*w
        a.pop()
    return a+[0]*(len(g)-1-len(a))
def add(*xs):
    return [sum(x[i] for x in xs if len(x)>i) for i in range(max(map(len,xs)))]
def scale(x,a):return [j*a for j in x]
def det(A):
    if not A:return 1
    return sum((-1)**j*y*det([x[:j]+x[j+1:] for x in A[1:]]) for j,y in enumerate(A[0]))
def norm(x,g):
    return abs(det([rem([0]*i+x,g) for i in range(len(g)-1)]))
def combos(b,g):
    b2=times(b,b)
    l=rem(add(times([1,4,-1],b),[0,-5,4],times([0,-1],b2)),g)
    r=rem(add([1,-6,17],times([0,0,-8],b),times([1,0,1],b2)),g)
    return l,r,gcd(*(norm(add(l,scale(r,u)),g) for u in range(-3,4)),norm(r,g))
if __name__=='__main__':
    for b in [[0,-4],[4,4],[2]]:
        print('Phi3',b,combos(b,[1,1,1]))
    print('Phi12',combos([2,0,0,-2],[1,0,-1,0,1]))
