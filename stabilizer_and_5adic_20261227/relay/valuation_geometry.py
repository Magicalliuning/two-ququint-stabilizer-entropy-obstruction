#!/usr/bin/env python3
"""Combinatorial part of the good-prime propagation theorem.

This file uses integers only. It does not import any exploration script.
All labels here are F5 indices. The residue characteristic is not fixed.
"""
from collections import Counter
from itertools import combinations, product
from functools import lru_cache
from pathlib import Path
import argparse
import json

I = range(5)
ROOT = Path(__file__).resolve().parent


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def orders(n):
    for r in product(range(n),repeat=n):
        if max(r)>0 and set(r)==set(range(max(r)+1)):
            yield r


@lru_cache(None)
def widths(m, allow_inner_zero):
    # width is the number of complete parallel lines in one valuation layer.
    return tuple(v for v in product(I,repeat=m) if sum(v)==5
                 and v[0] and v[-1] and (allow_inner_zero or min(v)>0))


def levels(edges, r, w):
    return tuple((tuple(i for i,b in zip(edges,r) if b==j),k) for j,k in enumerate(w))


def doubles_ordered(r,s):
    # A first step and its double. We use only necessary comparisons.
    pairs = [sorted((r[i],r[(i+1)%5])) for i in I]
    for i,j in product(I,repeat=2):
        a,b = pairs[i]
        c,d = pairs[j]
        if a<=c and b<=d and (s[i]>s[j] or (a+b<c+d and s[i]==s[j])):
            return False
    return True


def partitions_five():
    options = {r:[tuple(sorted(levels(I,r,w))) for w in widths(max(r)+1,False)]
               for r in orders(5)}
    check(len(options)==540, "five-row orders")
    out = set()
    pre, count = 0, 0
    for r,s in product(options,repeat=2):
        if doubles_ordered(r,s):
            pre += 1
            count += len(options[r])*len(options[s])
            out.update(product(options[r],options[s]))
    return sorted(out), pre, count


def partitions_four():
    # The empty diagonal row has index zero. Each edge with two nonempty
    # diagonal rows forces its valuation to occur on at least one entire line.
    opts = []
    for edges in ((1,2,3),(1,2,4)):
        choices = {tuple(sorted(levels(edges,r,w))) for r in orders(3)
                   for w in widths(max(r)+1,False)}
        opts.append(sorted(choices))
    return list(product(*opts))


def oriented_four(edges):
    return [levels(edges,r,w) for r in orders(3) for w in widths(max(r)+1,True)]


def pos(L,i):
    return next(q for q,(edges,_) in enumerate(L) if i in edges)


def inequalities(L,d):
    # Codes 2i and 2i+1 stand for the sizes of x_i and y_i.
    before = 0
    for edges,m in L:
        for i in edges:
            j = (i+d)%5
            if before+m<5:
                yield (2*i,2*j+1,1+before+m)
            if before>0:
                yield (2*i+1,2*j,6-before)
        before += m


def possible(c1,c2):
    # Upper bounds on sizes in basis 1. Basis 2 inequalities give lower
    # bounds in basis 1 using the five-point uncertainty relation.
    lo,hi = [1]*10,[5]*10
    for _ in range(100):
        old = (tuple(lo),tuple(hi))
        for x,y,w in c1:
            hi[x] = min(hi[x],w-lo[y])
            hi[y] = min(hi[y],w-lo[x])
        for x,y,w in c2:
            lo[x] = max(lo[x],12-w-hi[y])
            lo[y] = max(lo[y],12-w-hi[x])
        if any(a>b for a,b in zip(lo,hi)):
            return False
        if (tuple(lo),tuple(hi))==old:
            return True
    raise ValueError("nontermination in interval propagation")


def special_edge(L,d):
    # An extreme singleton class of width 3. The two factors of its
    # full-width table must both have size <= 2 by the opposite cut.
    if len(L)!=2:
        return None
    for j in (0,1):
        edges,n = L[j]
        if n!=3 or len(edges)!=1:
            continue
        i = edges[0]
        a = (i+d)%5
        pair = {2*i,2*a+1} if j==0 else {2*i+1,2*a}
        limited = {p for x,y,c in inequalities(L,d) if c<=3 for p in (x,y)}
        if pair<=limited:
            return [d,i,j]
    return None


def distinct_four():
    first,second = oriented_four((1,2,3)),oriented_four((1,2,4))
    cases = []
    comparable = 0
    for a,b in product(first,second):
        # e_1(1)-e_1(3) = e_2(1)-e_2(2)
        u = pos(a,1)-pos(a,3)
        v = pos(b,1)-pos(b,2)
        if ((u>0)-(u<0))!=((v>0)-(v<0)):
            continue
        comparable += 1
        if possible(list(inequalities(a,1)),list(inequalities(b,2))):
            e = special_edge(a,1) or special_edge(b,2)
            check(e is not None,"distinct basis obstruction missing")
            cases.append([a,b,e])
    return dict(orders=[len(first),len(second)],comparable=comparable,terminal=cases)


def sizes(layers,rows):
    cap = [4 if i in rows else 0 for i in I]
    pairs = []
    for d,L in enumerate(layers,1):
        for starts,n in L:
            edges = [(i,(i+d)%5) for i in starts]
            for i,j in edges:
                cap[i] = min(cap[i],n)
                cap[j] = min(cap[j],n)
            pairs.append((edges,n))
    for s in product(*(range(1,t+1) if t>0 else (0,) for t in cap)):
        if max(s)<=2 and s.count(2)<2:
            continue
        if all(all(s[i]+s[j]-1<=n for i,j in edges)
               and n<=sum(s[i]*s[j] for i,j in edges) for edges,n in pairs):
            yield s


def relabel(s,L,a,b):
    # New row i was old row a*i+b. Reverse an edge if its step is 3 or 4.
    ss = tuple(s[(a*i+b)%5] for i in I)
    new = []
    for d in (1,2):
        e = a*d%5
        h,t = (e,0) if e<=2 else (5-e,e)
        layer = L[h-1]
        new.append(tuple(sorted((tuple(i for i in I if (a*i+b+t)%5 in starts),n)
                                for starts,n in layer)))
    return ss,tuple(new)


def canonical(s,L):
    return min(relabel(s,L,a,b) for a in range(1,5) for b in I)


def compatible(T,L):
    # T_i is the set of nonzero diagonal positions of the reduced block.
    if len({(x-y)%5 for row in T for x,y in product(row,repeat=2)})<5:
        return False
    for d,layer in enumerate(L,1):
        used = set()
        for edges,n in layer:
            columns = {(y-x)%5 for i in edges for x in T[i] for y in T[(i+d)%5]}
            if len(columns)!=n or used & columns:
                return False
            used.update(columns)
        if len(used)!=5:
            return False
    return True


def positions(s,L):
    fix = [i for i in I if s[i]][:2]
    possible_rows = [[t for t in combinations(I,size) if i not in fix or 0 in t]
                     for i,size in enumerate(s)]
    for T in product(*possible_rows):
        if compatible(T,L):
            yield T


def horizontal(T,k):
    return tuple(tuple(sorted(k*x%5 for x in row)) for row in T)


def common(count):
    if count==5:
        opts,pairs,widthings = partitions_five()
        rows = tuple(I)
    else:
        opts = partitions_four()
        pairs,widthings = None,None
        rows = (1,2,3,4)
    patterns = Counter(canonical(s,L) for L in opts for s in sizes(L,rows))
    survivors = Counter()
    for s,L in sorted(patterns):
        for T in positions(s,L):
            key = min(horizontal(T,k) for k in range(1,5))
            survivors[key] += 1
    return dict(rank_pairs=pairs,with_widths=widthings,partitions=len(opts),
                sized=sum(patterns.values()),normalized=len(patterns),
                templates=[[T,k] for T,k in sorted(survivors.items())])


def basic():
    # All elementary support bounds in the argument.
    ss = [set(t) for n in range(1,6) for t in combinations(I,n)]
    for s,t in product(ss,repeat=2):
        check(len({(x-y)%5 for x in s for y in t})>=min(5,len(s)+len(t)-1),
              "five-point count")
    for n in (10,11,12):
        check(6*((n-8)*(n-9)//2+4)<n*(n-1)//2, "same-line pairs")
    for a,b in product((2,3),repeat=2):
        if a+b<=5:
            check(6*(a+b-1)-a*b>=14, "missing line")
    # Verify the distinct-basis implication on all five-row weak orders
    # without assuming that the inner width of each layer is positive.
    good = 0
    for r in orders(5):
        m = max(r)
        ok = False
        for i in I:
            if r[i]:
                continue
            # A singleton in x_i or y_{i+1} would require that all but one
            # of the ranks vanish and the exception be adjacent to i.
            if not (r.count(0)==4 and (r[(i-1)%5] or r[(i+1)%5])):
                ok = True
        check(ok and m>0,"minimum edge")
        good += 1
    return dict(five_point_pairs=len(ss)**2,minimum_edge_orders=good)


def compute():
    out = dict(basic=basic(),distinct_four=distinct_four(),four=common(4),five=common(5))
    return json.loads(json.dumps(out))


def verify(cert,result):
    for key in result:
        check(key in cert and json.dumps(cert[key],sort_keys=True)==json.dumps(result[key],sort_keys=True),key)
    check(set(cert)==set(result),"keys")


def tamper(cert,result):
    for key in ("comparisons","edge","orbit","positions","rank_pairs","minimum","template"):
        bad=json.loads(json.dumps(cert))
        if key=="comparisons":
            bad["distinct_four"]["comparable"]+=1
        elif key=="edge":
            bad["distinct_four"]["terminal"][0][2][0]+=1
        elif key=="orbit":
            bad["four"]["normalized"]+=1
        elif key=="positions":
            bad["five"]["templates"][0][0][0]=[]
        elif key=="rank_pairs":
            bad["five"]["rank_pairs"]+=1
        elif key=="minimum":
            bad["basic"]["minimum_edge_orders"]-=1
        else:
            bad["four"]["templates"].pop()
        try:
            verify(bad,result)
        except ValueError as reason:
            print("REJECT",key,reason)
        else:
            raise RuntimeError(key)
    check(possible([(2,3,3)],[(4,5,3)]),"compatible inequalities")
    check(not possible([(2,3,3)],[(2,3,3)]),"incompatible inequalities")
    print("CONTROL compatible and incompatible size bounds distinguished")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    file=ROOT/"valuation_geometry.json"
    result=compute()
    if args.generate:
        file.write_text(json.dumps(result,indent=2)+"\n")
    cert=json.loads(file.read_text())
    verify(cert,result)
    print("basic",result["basic"])
    a=result["distinct_four"]
    print("distinct",a["orders"],a["comparable"],len(a["terminal"]))
    for name in ("four","five"):
        print(name,result[name])
    if args.tamper:
        tamper(cert,result)
    print("VERIFIED geometry reduction")
