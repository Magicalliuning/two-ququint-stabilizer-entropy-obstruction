#!/usr/bin/env python3
"""Finite obstruction for a zero principal block on a single Weyl hyperplane.
Exact arithmetic in F11. The first row in the join is not quotient-reduced.
No external data or dependencies.
"""
import argparse
from collections import defaultdict
from copy import deepcopy
from itertools import product
import json
from pathlib import Path

P = 11
C = pow(26, -1, P)
U = range(1, P)
I = range(5)
W = [pow(3, k, P) for k in I]
A = [(0,1), (0,2)] + [(u,v) for u in (1,2) for v in I]
ROOT = Path(__file__).resolve().parent


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def fourier_inverse(h):
    return tuple(sum(h[t]*W[-i*t%5] for t in I)*pow(5,-1,P)%P for i in I)


def twin(x):
    return C*pow(x,-1,P)%P


def catalogs():
    require(C == 3 and W == [1,3,9,5,4] and pow(3,5,P)==1, "constants")
    traces = set()
    for a,b in product(U,repeat=2):
        row = fourier_inverse((1,a,b,twin(b),twin(a)))
        if row[0] == 0:
            traces.add(row[1:])
    profiles = set()
    pairs = 0
    for tail in product(U,repeat=4):
        h = (1,) + tail
        x = fourier_inverse(h)
        if x[0]:
            continue
        y = fourier_inverse([twin(h[-i%5]) for i in I])
        if y[0]:
            continue
        pairs += 1
        require(all(bool(a)==bool(b) for a,b in zip(x,y)), "one-sided zero")
        profiles.add(tuple(a*b%P for a,b in zip(x[1:], y[1:])))
    require(len(traces)==4 and all(sorted(v)==[3,4,6,10] for v in traces), "traces")
    require(pairs == 44 and len(profiles)==12, "catalog size")
    return sorted(traces), sorted(profiles), pairs


def normalize(x):
    r = pow(next(a for a in x if a), -1, P)
    return tuple(t*r%P for t in x)


def rays():
    """Projective column orbits under X, Z, a chirp, and the Fourier transform."""
    pending = {(0,)*j+(1,)+t for j in I for t in product(range(P), repeat=4-j)}
    require(len(pending)==16105, "projective count")
    out = []
    while pending:
        root = min(pending)
        pending.remove(root)
        todo = [root]
        size = 0
        while todo:
            x = todo.pop()
            size += 1
            for y in (x[-1:]+x[:-1],
                      tuple(t*w%P for t,w in zip(x,W)),
                      tuple(t*W[j*j%5]%P for j,t in enumerate(x)),
                      tuple(sum(t*W[i*j%5] for j,t in enumerate(x))%P for i in I)):
                z = normalize(y)
                if z in pending:
                    pending.remove(z)
                    todo.append(z)
        out.append((root, size))
    require(sum(n for _,n in out)==16105, "orbit mass")
    return out


def permutations():
    index = {a:i for i,a in enumerate(A)}
    index.update({(-u%5,-v%5):i for i,(u,v) in enumerate(A)})
    require(len(index)==24, "label representatives")
    maps = {tuple(index[(a*u+b*v)%5,(c*u+d*v)%5] for u,v in A)
            for a,b,c,d in product(I, repeat=4) if (a*d-b*c)%5==1}
    require(len(maps)==60 and all(len(set(m))==12 for m in maps), "projective permutations")
    return sorted(maps)


def displacement(x, u, v):
    return tuple(x[(j-u)%5]*W[(j-3*u)*v%5]%P for j in I)


def possible_rows(x, tr, allowed):
    # X is normalized by its first nonzero entry. Solve for that entry of Y.
    j = x.index(1)
    d = [(displacement(x,u,v),displacement(x,-u,-v)) for u,v in A]
    for tail in product(range(P),repeat=4):
        y = list(tail)
        y.insert(j,0)
        y[j] = (tr-sum(a*b for a,b in zip(x,y)))%P
        a,b,c,d0,e = y
        row = []
        for (h,i,k,l,m),(r,s,t,u,v) in d:
            g = (a*h+b*i+c*k+d0*l+e*m)%P
            z = (a*r+b*s+c*t+d0*u+e*v)%P
            val = g*z%P
            if bool(g) != bool(z) or val not in allowed:
                break
            row.append(val)
        else:
            yield tuple(row)


def row_sets(reps, profiles):
    allowed = {x for v in profiles for x in v}
    require(allowed=={0,1,3,5,9}, "alphabet")
    perms = permutations()
    sets = {}
    counts = {}
    for tr in (3,4,6,10):
        base = set()
        counts[tr] = []
        for x,size in reps:
            rows = list(possible_rows(x,tr,allowed))
            counts[tr].append(len(rows))
            base.update(rows)
        # Superset is sufficient. Conjugation by a generator permutes
        # nonzero labels up to phases, which cancel in A(a)A(-a).
        sets[tr] = sorted({tuple(r[j] for j in m) for r in base for m in perms})
    return sets, counts


def join(traces, profiles, sets):
    # order all rows by trace 6,10,4,3. All prefixes, including row 1,
    # are tested in absolute coordinates. A bit corresponds to one row.
    order = [6,10,4,3]
    projected = [tuple(v[traces.index(t)] for t in order) for v in profiles]
    masks = []
    for t in order:
        row = defaultdict(int)
        for k,r in enumerate(sets[t]):
            for j,z in enumerate(r):
                row[j,z] |= 1 << k
        masks.append(row)
    trans = [defaultdict(set) for _ in order]
    for v in projected:
        for i in range(4):
            trans[i][v[:i]].add(v[i])
    counts = [0]*4
    def extend(i, cols):
        candidates = (1 << len(sets[order[i]]))-1
        for j,word in enumerate(cols):
            keep = 0
            for s in trans[i][word]:
                keep |= masks[i][j,s]
            candidates &= keep
            if not candidates:
                return
        while candidates:
            bit = candidates & -candidates
            candidates -= bit
            counts[i] += 1
            if i<3:
                r = sets[order[i]][bit.bit_length()-1]
                extend(i+1, [w+(s,) for w,s in zip(cols,r)])
    extend(0,[() for _ in A])
    require(counts[-1]==0, "a compatible array survived")
    return counts


def recompute():
    traces, profiles, pairs = catalogs()
    reps = rays()
    sets, hits = row_sets(reps,profiles)
    by_trace = {str(t):dict(hits=hits[t], mass=sum(c*n for c,(_,n) in zip(hits[t],reps)),
                           patterns=len(sets[t])) for t in hits}
    levels = [join(t,profiles,sets) for t in traces]
    data = dict(prime=P, c=C, omega=W[1], labels=A, traces=traces, pairs=pairs,
                profiles=profiles, orbits=reps, rows=by_trace, join_order=[6,10,4,3], levels=levels)
    return json.loads(json.dumps(data))


def verify(cert, expected):
    # Compare canonical JSON including scalar types. No numerical digest is trusted.
    for name in expected:
        require(name in cert and json.dumps(cert[name], sort_keys=True) ==
                json.dumps(expected[name], sort_keys=True), name)
    require(set(cert)==set(expected), "fields")


def controls(cert, expected):
    for name in ("prime","omega","labels","traces","profiles","orbits","rows","levels"):
        altered = deepcopy(cert)
        if name in ("prime","omega"):
            altered[name] += 1
        elif name == "rows":
            altered[name]["6"]["patterns"] += 1
        elif name == "orbits":
            altered[name][0][1] += 1
        elif name == "levels":
            altered[name][0][-1] = 1
        else:
            altered[name][0][0] += 1
        try:
            verify(altered,expected)
        except ValueError as error:
            require(str(error)==name,"wrong control")
            print("REJECT",name)
        else:
            raise RuntimeError(name)
    # Independent positive control for the join. Put the same catalog row in
    # each column. Each partial table is then extendible, so a correct test
    # must report a survivor instead of a contradiction.
    tr = tuple(cert["traces"][0])
    v = cert["profiles"][0]
    sets = {t:[(z,)*12] for t,z in zip(tr,v)}
    try:
        join(tr,[v],sets)
    except ValueError as error:
        require(str(error)=="a compatible array survived","bad positive control")
        print("CONTROL a compatible synthetic input survives the join")
    else:
        raise RuntimeError("positive control")


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args = cli.parse_args()
    data = recompute()
    filename = ROOT / "local11.json"
    if args.generate:
        filename.write_text(json.dumps(data,indent=2)+"\n")
    cert = json.loads(filename.read_text())
    verify(cert,data)
    print("traces",cert["traces"])
    print("paired columns",cert["pairs"],"profiles",len(cert["profiles"]))
    print("column orbits",len(cert["orbits"]),"mass",sum(n for _,n in cert["orbits"]))
    for t,obj in cert["rows"].items():
        print("trace",t,"admissible matrices",obj["mass"],"patterns",obj["patterns"])
    print("join order",cert["join_order"],"counts",cert["levels"])
    if args.tamper:
        controls(cert,data)
    print("VERIFIED F11 hyperplane zero-block exclusion")
