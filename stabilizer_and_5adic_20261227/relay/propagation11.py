#!/usr/bin/env python3
"""Exact verification of F11 trace/valuation pattern exclusion.
The only input mathematically assumed is that each principal block is nonzero.
"""
from collections import Counter
from itertools import product, combinations
from pathlib import Path
from copy import deepcopy
import argparse
import json

I = range(5)
ROOT = Path(__file__).resolve().parent


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def primitive_traces():
    """All five-line traces from the 100 frequency assignments, modulo AGL(1,5)."""
    T = Counter()
    for a,b in product(range(1,11), repeat=2):
        freq = [1,a,b,3*pow(b,-1,11)%11,3*pow(a,-1,11)%11]
        p = tuple(sum(x*pow(3,(-i*t)%5,11) for t,x in enumerate(freq))*9%11 for i in I)
        check(sum(p)%11==1, "trace normalization")
        for h in (1,2):
            check(sum(p[i]*p[(i+h)%5] for i in I)%11 == 4, "axial correlation")
        T[min(tuple(p[(i*u+v)%5] for i in I) for u in range(1,5) for v in I)] += 1
    check(len(T)==7 and sum(T.values())==100, "trace classes")
    return T


def weak_orders():
    for r in product(I, repeat=5):
        if max(r)>0 and set(r)==set(range(max(r)+1)):
            yield r


def candidates(p,d,orders):
    res = {}
    for r in orders:
        counts = tuple(4*sum(p[i]*p[(i+d)%5] for i in I if r[i]==level)%11
                       for level in range(max(r)+1))
        if counts[0] and counts[-1] and sum(counts)==5:
            res[r] = counts
    return res


def monotone(r,s):
    # delta(i,2) = delta(i,1) + delta(i+1,1).
    pairs = [sorted((r[i],r[(i+1)%5])) for i in I]
    for i,j in product(I,repeat=2):
        a,b = pairs[i]
        c,d = pairs[j]
        if a<=c and b<=d:
            if s[i]>s[j] or (a+b<c+d and s[i]==s[j]):
                return False
    return True


def full_allowed(r,d):
    # Even numbers stand for X_i, odd numbers for Y_i.
    possible = set()
    for i in I:
        prev = (i-d)%5
        if r[i]==max(r) and r[prev]==0:
            possible.add(2*i)
        if r[i]==0 and r[prev]==max(r):
            possible.add(2*i+1)
    return possible


def cuts(r,n,d):
    for i in I:
        j = (i+d)%5
        a = sum(n[:r[i]+1])
        b = sum(n[r[i]:])
        if a<=2:
            yield {2*i,2*j+1},a
        if b<=2:
            yield {2*i+1,2*j},b


def possible_distinct(r,s,n,m):
    for a,b,d,x,h in [(r,n,1,s,2),(s,m,2,r,1)]:
        full = full_allowed(x,h)
        for points, width in cuts(a,b,d):
            if len(points & full) < 3-width:
                return False
    return True


def classes(r,s,n,m):
    for d,z,w in [(1,r,n),(2,s,m)]:
        for level, count in enumerate(w):
            edges = [(i,(i+d)%5) for i in I if z[i]==level]
            yield edges,count


def configurations(r,s,n,m):
    # Once all row traces are nonzero, both directions have at least two
    # nonempty level sets, so a diagonal block has between 1 and 4 positions.
    c = list(classes(r,s,n,m))
    for sizes in product(range(1,5),repeat=5):
        if all(sizes[i]+sizes[j]<=q+1 for edges,q in c for i,j in edges):
            yield sizes


def surviving_size(sizes, partitions):
    # Necessary for the two different nonzero horizontal modulation moments.
    if max(sizes)>2:
        return True
    two = {i for i,x in enumerate(sizes) if x==2}
    if len(two)<=1:
        return False
    if len(two)>2:
        return True
    for edges,width in partitions:
        if width == 2 and two <= {x for edge in edges for x in edge}:
            return False
    return True


def horizontal_checks():
    # Finite parts of the five-dimensional support lemma.
    for p in range(10,13):
        check(6*((p-8)*(p-9)//2+4) < p*(p-1)//2,"pair count")
    for a,b in product(range(2,5),repeat=2):
        if a+b<=5:
            check(6*(a+b-1)-a*b>=14,"empty line")
    sets = [set(t) for k in range(1,6) for t in combinations(I,k)]
    for a,b in product(sets,repeat=2):
        check(len({(i-j)%5 for i in a for j in b})>=min(5,len(a)+len(b)-1),"five-point sum")
    return len(sets)**2


def compute():
    orders = list(weak_orders())
    check(len(orders)==540,"ordered partitions")
    rows = []
    totals = Counter()
    for t,mass in sorted(primitive_traces().items()):
        first,second = [candidates(t,d,orders) for d in (1,2)]
        pairs = []
        for r,s in product(first,second):
            if not monotone(r,s):
                continue
            n,m = first[r],second[s]
            totals["level_pairs"] += 1
            check(all(t),"trace-zero branch should have ended before the geometry")
            check(not possible_distinct(r,s,n,m),"possible different horizontal bases")
            sizes = list(configurations(r,s,n,m))
            for x in sizes:
                check(not surviving_size(x,list(classes(r,s,n,m))),"possible joint diagonal")
                totals["size_patterns"] += 1
                if sum(x)==7:
                    totals["two_double_rows"]+=1
            pairs.append(dict(rank1=r,rank2=s,width1=n,width2=m,sizes=sizes))
        rows.append(dict(trace=t,mass=mass,level_counts=[len(first),len(second)],pairs=pairs))
    out = dict(prime=11,orders=len(orders),five_point_cases=horizontal_checks(),
               totals=dict(totals),classes=rows)
    return json.loads(json.dumps(out))


def verify(cert,data):
    for k in data:
        check(k in cert and json.dumps(data[k],sort_keys=True)==json.dumps(cert[k],sort_keys=True),k)
    check(set(data)==set(cert),"keys")


def controls(cert,data):
    for test in ("prime","orders","mass","trace","rank","width","sizes","totals"):
        bad = deepcopy(cert)
        first = next(c for c in bad["classes"] if c["pairs"])
        case = first["pairs"][0]
        if test in ("prime","orders"):
            bad[test] += 1
        elif test=="totals":
            bad["totals"]["size_patterns"] += 1
        elif test=="mass":
            first["mass"] += 1
        elif test=="trace":
            first["trace"][0] += 1
        elif test=="sizes":
            case["sizes"].pop()
        else:
            case[test+"1"][0] += 1
        try:
            verify(bad,data)
        except ValueError as reason:
            print("REJECT",test,"-",reason)
        else:
            raise RuntimeError(test)
    check(surviving_size((2,2,1,1,1), [([(0,1)],3)]),"control: not all double pairs conflict")
    check(not surviving_size((2,1,2,1,1),[([(0,1),(2,3)],2)]),"two linked doubles")
    check(monotone((0,0,0,0,1),(0,0,0,1,1)),"realizable orders")
    print("CONTROL unlinked double rows and realizable orders accepted")


if __name__=="__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args = cli.parse_args()
    data = compute()
    filename = ROOT / "propagation11.json"
    if args.generate:
        filename.write_text(json.dumps(data,indent=2)+"\n")
    obj = json.loads(filename.read_text())
    verify(obj,data)
    for e in obj["classes"]:
        print(e["trace"],"mass",e["mass"],"orders",e["level_counts"],
              "pairs",len(e["pairs"]),"sizes",sum(len(v["sizes"]) for v in e["pairs"]))
    print("ordered partitions",obj["orders"],"five-point checks",obj["five_point_cases"],obj["totals"])
    if args.tamper:
        controls(obj,data)
    print("VERIFIED F11 propagation patterns")
