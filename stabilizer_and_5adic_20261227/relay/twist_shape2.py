from twist_masks import *
from collections import Counter
S=json.load(open('twist_shapes.json'))
proj=lambda x,u:(x%5*(u%5)+(x//5)*(u//5))%5
def lists(A,B,q):
    return [[sum(proj(x,q)==j for x in Y) for j in I] for Y in (A,B)]
def form(A,B,prnt=False):
    opts=[lists(A,B,5*i+j) for i,j in LINES]
    def comp(row):
        a,b=row
        return any(x*y for x,y in zip(a,b))
    opts=[q for q in opts if not comp(q)]
    if not opts: return 'ERROR'
    if prnt:
        print(opts)
    a,b=sorted(opts[0])
    return ''.join(map(str,a))+' '+''.join(map(str,b))
print(Counter(form(*s) for s in S))
