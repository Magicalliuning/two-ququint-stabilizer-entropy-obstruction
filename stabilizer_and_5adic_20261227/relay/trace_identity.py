from itertools import product
f=(1,2,1,0,1,1,2,2,1)
for a in product((0,1,2),repeat=8):
    b=[sum(x*y for i,x in enumerate(a) for j,y in enumerate(a) if i+j==k)%3 for k in range(15)]
    b[0]=(b[0]+1)%3
    q=[0]*7
    for i in range(6,-1,-1):
        q[i]=b[8+i]
        for j,h in enumerate(f):
            b[i+j]=(b[i+j]-q[i]*h)%3
    if not any(b):
        print(a,q)
        break
