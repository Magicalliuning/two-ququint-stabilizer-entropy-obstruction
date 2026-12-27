#!/usr/bin/env python3
"""Pure-modulation orbit cover for the one-coordinate reflection.

The order of position coordinates in this file is (s,i), where -i is
the reflected coordinate. The main checker transposes the grid once.
"""
from itertools import product
from local3 import ADD,MUL,W,ETA,I,power,total,check
from negation_lift import CUBE,move

L=((1,0),(0,1),(1,1),(1,2),(1,3),(1,4))


def star(a,b):
    return a*3%5,b*2%5


def row_line(a,b,m):
    y=MUL[1+m//5][MUL[ETA][W[m%5]]]
    z=bytearray(25)
    for k in range(4):
        z=bytearray(ADD[z[s*5+i]][MUL[y][W[(-a*s-b*i)%5]]] for s in I for i in I)
        a,b=star(a,b)
        y=CUBE[y]
    return bytes(z)


LET=[[row_line(a,b,q) for q in range(10)] for a,b in L]


def move_map(a,b,c):
    # Read the old p at (a*s+c,b*i).
    lookup={t:(i,q) for i,l in enumerate(LET) for q,t in enumerate(l)}
    check(len(lookup)==60,"letters")
    M=[None]*6
    for j,row in enumerate(LET):
        k=[lookup[bytes(t[5*((a*s+c)%5)+(b*i)%5] for s in I for i in I)] for t in row]
        check(len(set(i for i,q in k))==1,"single source")
        M[k[0][0]]=(j,bytes(q for i,q in k))
    check(None not in M,"orbit permutation")
    return M


def rebuild(b):
    return bytes(total([1]+[LET[i][q][s] for i,q in enumerate(b)]) for s in range(25))


def test(p):
    check(total(p)==1,"trace")
    check(all(p[5*s+(-i)%5]==CUBE[p[5*s+i]] for s in I for i in I),"conjugate")
    for a,b in L:
        h=total(MUL[p[5*s+i]][W[(a*s+b*i)%5]] for s in I for i in I)
        check(power(h,10)==2,"pure")


def mixed_data():
    lines=set()
    for a,b in L:
        for k in range(4):
            lines.add((a,b))
            a,b=star(a,b)
    check(len(lines)==24 and (0,0) not in lines,"modulation cover")
    gen=[move_map(2,1,0),move_map(1,2,0),move_map(1,1,1)]
    seen=set()
    data=[]
    for k in product(range(10),repeat=6):
        b=bytes(k)
        if b in seen:
            continue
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
    check(len(data)==len({p for p,_ in data})==12654,"orbits")
    check(len(seen)==sum(n for p,n in data)==10**6,"mass")
    return sorted(data)
