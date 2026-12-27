from local_line_probe import *
for p in (3,11):
    plus,mul,hset,twin,w,inv=make(p)
    tab=Counter()
    profiles=Counter()
    ratios=Counter()
    for v in product(hset,repeat=4):
        h=(hset[0],)+v
        g=[twin[h[-i%5]] for i in range(5)]
        A=inv(h);B=inv(g)
        if A[0] or B[0]: continue
        s=tuple(mul[a][b] for a,b in zip(A,B))
        tab[s]+=1
        profiles[(sum(a!=0 for a in A),sum(a!=0 for a in B))]+=1
        if all(A[1:]) and all(B[1:]):
            ratios[tuple(sorted(h))]+=1
    print(p,profiles,len(tab),Counter(tab.values()))
    print('s',tab.most_common(21))
    print('ratios',ratios.most_common(25))
