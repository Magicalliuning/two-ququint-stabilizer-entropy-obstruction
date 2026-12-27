from twist_masks import *
S=set()
for g in tmasks():
    for m in range(1<<10):
        sub=tuple(sorted(i for j,i in enumerate(g) if (m>>j)&1))
        if len({i//5 for i in sub})>=4:S.add(sub)
print(len(S))
test({k:() for k in S})
