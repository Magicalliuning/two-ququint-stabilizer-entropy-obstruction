from itertools import product
def trim(a):
    v=[x%3 for x in a]
    while v and v[-1]==0:v.pop()
    return tuple(v)
def div(A,B):
    A=list(A)
    Q=[0]*len(A)
    while len(A)>=len(B):
        q=A[-1]*B[-1]%3
        k=len(A)-len(B)
        Q[k]=q
        for i,x in enumerate(B):
            A[i+k]=(A[i+k]-q*x)%3
        A=list(trim(A))
    return trim(Q),trim(A)
f=trim((1,-1,1,0,1,1,-1,-1,1))
print(f)
for n in range(1,5):
    for c in product(range(3),repeat=n):
        g=c+(1,)
        while not div(f,g)[1]:
            f=div(f,g)[0]
            print('divisor',g)
print('remaining',f)
