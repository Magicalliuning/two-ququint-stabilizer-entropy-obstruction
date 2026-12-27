from twist_masks import *
proj=lambda x,u:(x%5*(u%5)+(x//5)*(u//5))%5
lsd=[[bit([x for x in L if proj(x,5*i+j)==k]) for k in I] for i,j in LINES]
def classify(a,b):
    for row in lsd:
        if sum(t&a==t or t&b==t for t in row)>=2:return 2
    for row in lsd:
        if a==row[0] or b==row[0]:
            Y=b if a==row[0] else a
            if any((Y&t).bit_count()==4 for t in row):
                return 1
    return 0
def short(supp):
    reprs=[x for x in L if x<neg(x)]
    a0={0}
    for s in supp:
        a=bit(s)
        b=a
        while b:
            if sum(bool(b&(31<<(5*i))) for i in range(5))>=4:
                a0.add(b)
            b=(b-1)&a
    allowed=[]
    for d in reprs:
        T=tr(d)
        allowed.append({bit(T[i] for i in pr(b)) for b in a0})
    print('upper sets',len(a0),flush=True)
    pals=[0]+reprs
    def fill(mask):
        return sum((1<<a) + ((1<<neg(a)) if a else 0) for i,a in enumerate(pals) if mask>>i&1)
    r=range(1<<13)
    t=[fill(i) for i in r]
    bs=[[bit(ls(s,neg(d)) for s in pr(b)) for b in t] for d in reprs]
    cnt=Counter()
    passes=[]
    for a in range(1,1<<13):
        b=8191^a
        while b:
            if a<b:
                A=t[a]
                if all((A&p[b]) in q for p,q in zip(bs,allowed)):
                    B=t[b]
                    i=classify(A,B)
                    cnt[i]+=1
                    if i==0:passes.append((pr(A),pr(B)))
            b=(b-1)&(8191^a)
    print(cnt)
    print(passes[:10])
if __name__=='__main__':
    short(read())
