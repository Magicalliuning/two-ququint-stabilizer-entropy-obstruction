from local3 import *
from collections import Counter
from functools import lru_cache
J=[a for a in E if power(a,9)==a]
def line(q,s,t):
    r=MUL[ETA][W[q]]
    a=1
    y=0
    for k in range(4):
        y=ADD[y][MUL[r][W[(-a*t)%5]]]
        r=power(r,3)
        a=a*2%5
    return MUL[s][y]
L=[[line(q,s,t) for t in I] for s in (1,2) for q in I]
def diag(key):
    return bytes(total([1]+[L[z][(i*a+x*b)%5] for z,(a,b) in zip(key,LINES)]) for i in I for x in I)
def conditions(p):
    # row 0 constant
    if p[0] not in (1,2) or len(set(p[:5]))>1:return 0
    if not all(total(MUL[p[5*i]][p[5*i+d]] for i in (1,2,3,4))==2 for d in (1,2,3,4)):return 1
    hit=[i for i in (1,2) if MUL[p[0]][total(p[5*i+1:5*i+5])]==2]
    if not hit:return 2
    return len(hit)+2
def run():
    print(J,L,flush=True)
    c=Counter()
    res=[]
    for k in product(range(10),repeat=5):
        f=[total(L[z][t] for z in k) for t in I]
        if len(set(f))>1:continue
        for a in range(10):
            p=diag((a,)+k)
            q=conditions(p)
            c[q]+=1
            if q>=3:res.append((k,a,list(p)))
    print(c,len(res),res[:5])
    json.dump(res,open('twist_p.json','w'))
if __name__=='__main__':run()
