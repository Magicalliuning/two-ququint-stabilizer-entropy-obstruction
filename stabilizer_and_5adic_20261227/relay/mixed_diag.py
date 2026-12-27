from negation_lift import *
from collections import Counter
from itertools import combinations
L=((1,0),(0,1),(1,1),(1,2),(1,3),(1,4))
def star(a,b):
    return a*3%5,b*2%5
def row_line(a,b,m):
    y=MUL[1+m//5][MUL[ETA][W[m%5]]]
    z=bytearray(25)
    for k in range(4):
        z=bytearray(ADD[z[i*5+s]][MUL[y][W[(-a*i-b*s)%5]]] for i in I for s in I)
        a,b=star(a,b)
        y=CUBE[y]
    return bytes(z)
LET=[[row_line(a,b,q) for q in range(10)] for a,b in L]
def move_map(a,b,c):
    # Read the old p at (a*i+c,b*s).
    lookup={t:(i,q) for i,l in enumerate(LET) for q,t in enumerate(l)}
    check(len(lookup)==60,'letters')
    M=[None]*6
    for j,row in enumerate(LET):
        k=[lookup[bytes(t[5*((a*i+c)%5)+(b*s)%5] for i in I for s in I)] for t in row]
        check(len(set(i for i,q in k))==1,'single source')
        M[k[0][0]]=(j,bytes(q for i,q in k))
    return M
def rebuild(b):
    return bytes(total([1]+[LET[i][q][s] for i,q in enumerate(b)]) for s in range(25))
def test(p):
    check(total(p)==1,'trace')
    check(all(p[5*i+(-s)%5]==CUBE[p[5*i+s]] for i in I for s in I),'conj')
    for a,b in L:
        h=total(MUL[p[5*i+s]][W[(a*i+b*s)%5]] for i in I for s in I)
        check(power(h,10)==2,'pure')
def mixed_data():
    gen=[move_map(2,1,0),move_map(1,2,0),move_map(1,1,1)]
    seen=set()
    data=[]
    for k in product(range(10),repeat=6):
        b=bytes(k)
        if b in seen:continue
        acc=[b]
        seen.add(b)
        for t in acc:
            for op in gen:
                q=move(t,op)
                if q not in seen:
                    seen.add(q)
                    acc.append(q)
        p=rebuild(b)
        test(p)
        data.append((p,len(acc)))
    check(len(seen)==10**6,'mass')
    return sorted(data)
def save():
    data=mixed_data()
    print(len(data),Counter(m for p,m in data),flush=True)
    json.dump([[list(p),m] for p,m in data],open('mixed_p.json','w'))
def read():
    return [(bytes(p),n) for p,n in json.load(open('mixed_p.json'))]
if __name__=='__main__':
    save()
