from twist_probe import *
from functools import lru_cache
import json
L=range(25)
def ls(a,b):
    return (a//5+b//5)%5*5+(a%5+b%5)%5
def mult(a,c):
    return (a//5*c%5)*5+a*c%5
def neg(a):
    return mult(a,-1)
def sp(K):
    return tuple(i for i in L if any(c[i] for c in K))
def canon(K):
    K=list(K)
    pivots=[]
    for k in range(25):
        i=next((i for i in range(len(K)) if K[i][k]),None)
        if i==None:continue
        b=K.pop(i)
        b=b.translate(MUL[INV[b[k]]]+bytes(175))
        def red(c):
            if not c[k]:return c
            T=MUL[NEG[c[k]]]
            return bytes(ADD[x][T[y]] for x,y in zip(c,b))
        K=[red(c) for c in K]
        pivots=[red(c) for c in pivots]
        pivots.append(b)
    return tuple(pivots)
def projective(K):
    J=tuple(x for x in E if power(x,9)==x)
    for j in range(len(K)):
        for coeff in product(J,repeat=len(K)-1-j):
            a=K[j]
            for r,c in enumerate(coeff,j+1):
                if c:
                    t=MUL[c]
                    a=bytes(ADD[x][t[y]] for x,y in zip(a,K[r]))
            yield a
def masks():
    allkern=set()
    for g in tmasks():
        for S in smasks():
            ker=[]
            for v in nullspace(sorted(ALL-set(S)),g):
                r=bytearray(25)
                for i,t in zip(g,v):r[i]=t
                ker.append(bytes(r))
            if ker:allkern.add(canon(ker))
    print('kernels',Counter(map(len,allkern)),flush=True)
    supp=defaultdict(set)
    for k in allkern:
        for v in projective(k):
            supp[sp((v,))].add(v)
    print('supports',Counter((len(s),len(q)) for s,q in supp.items()),flush=True)
    json.dump({','.join(map(str,s)):[list(v) for v in sorted(q)] for s,q in sorted(supp.items())},open('twist_table.json','w'))
def read():
    return {tuple(map(int,x.split(','))):[bytes(y) for y in q] for x,q in json.load(open('twist_table.json')).items()}
def bit(t):
    return sum(1<<k for k in t)
def tr(d):
    e=1 if d>=5 else 5
    return [ls(mult(e,s//5),mult(d,s%5)) for s in L]
def pr(A):
    return tuple(i for i in L if A>>i&1)
def test(supp):
    print('supports',Counter((len(s),len(q)) for s,q in supp.items()),flush=True)
    rows=Counter()
    for s in supp:
        u=min(tuple(sorted(Counter((x%5+k*(x//5))%5 for x in s).values())) for k in I)
        rows[u]+=1
    print('geometric',rows,flush=True)
    reprs=[x for x in L if x<neg(x)]
    allowed={d: {0}|{bit(tr(d)[i] for i in s) for s in supp} for d in reprs}
    pals=[0]+reprs
    def fill(mask):
        return sum((1<<a) + ((1<<neg(a)) if a else 0) for i,a in enumerate(pals) if mask>>i&1)
    r=range(1<<13)
    t=[fill(i) for i in r]
    bs=[[bit(ls(s,neg(d)) for s in pr(b)) for b in t] for d in reprs]
    cnt=Counter()
    n=Counter()
    passes=[]
    for a in range(1,1<<13):
        b=8191^a
        while b:
            if a<b:
                A=t[a]
                for i,d in enumerate(reprs):
                    if (A&bs[i][b]) not in allowed[d]:
                        cnt[i]+=1
                        break
                else:
                    B=t[b]
                    n[tuple(sorted((A.bit_count(),B.bit_count())))]+=1
                    passes.append((pr(A),pr(B)))
            b=(b-1)&(8191^a)
    print(n,len(passes),cnt)
    print(passes[:10])
    json.dump(passes,open('twist_shapes.json','w'))
if __name__=='__main__':
    import sys
    if 'r' not in sys.argv:masks()
    test(read())
