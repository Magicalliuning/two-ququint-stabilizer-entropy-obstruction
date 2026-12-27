#!/usr/bin/env python3
"""Finite checks for the symmetry section, including exact interpolation of minors."""
from itertools import product
from functools import lru_cache
from math import isqrt
from pathlib import Path
import json
import sys

BASE = Path(__file__).resolve().parent / "base"
sys.path.insert(0, str(BASE))
import order13 as old

if not __debug__:
    raise RuntimeError("Use ordinary Python without -O")


def require(ok, label):
    if not ok:
        raise ValueError(label)


G = list(product(range(5), repeat=2))
Z = (0, 0)
index = dict(zip(G, range(25)))


def add(x, y, m=1):
    return tuple((a+m*b) % 5 for a, b in zip(x, y))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y)) % 5


def cyclic(x):
    (a, b), (c, d) = x
    return ((-c % 5, -d % 5), ((a+d) % 5, (b+c+3*d) % 5))


def form(x, y):
    return (dot(x[1], y[0])-dot(x[0], y[1])) % 5


def symplectic():
    basis = [((1, 0), Z), ((0, 1), Z), (Z, (1, 0)), (Z, (0, 1))]
    for a, b in product(basis, repeat=2):
        require(form(a, b) == form(cyclic(a), cyclic(b)), "symplecticity")
    orbits = set()
    for a in product(G, repeat=2):
        if a == (Z, Z):
            continue
        v, orbit = a, set()
        for _ in range(13):
            orbit.add(v)
            v = cyclic(v)
        require(v == a and len(orbit) == 13, "order")
        orbits.add(frozenset(orbit))
    require(len(orbits) == 48, "orbits")
    size = 624*125*24*5
    require(size == 2**7 * 3**2 * 5**4 * 13 == 9360000, "group")
    require(2*625*size == 11700000000, "orbit")
    print("Sp", size, "order-13 cycles", len(orbits), "ray orbit", 2*625*size)


def order5():
    n = 0
    for a, k, u, v, j, y in product(range(1, 5), range(5), range(1, 5),
                                     range(5), range(1, 5), range(5)):
        A, B, C = 2*a % 5, -3*a % 5, a % 5
        def phase(x):
            return (A*x**3*pow(j,-1,5)+B*x*x+(C*j-k*pow(j,-1,5))*x) % 5
        require((phase(y+j)-phase(y)-a*y*y+k)%5 == 0, "recursion")
        c = (v-2*B*u)*j*pow(2*a*u, -1, 5) % 5
        H = ((v-2*B*u)**2*pow(4*a*u, -1, 5)-C*u) % 5
        D = (k*u-A*u**3*4) % 5
        lhs = phase(y-3*u)-phase(y+3*u)+v*y
        rhs = (-a*u*(y-c)**2+D)*pow(j, -1, 5)+j*H
        require((lhs-rhs)%5 == 0, "shifted square")
        n += 1
    require(n == 4**3*5**3 == 8000, "parameter count")
    require([(pow(j+1,-1,5)-pow(j,-1,5))%5 for j in (1,2,3)] == [2,4,2],
            "three phase slopes")
    print("order-5 recurrence and shifted square", n, "tuples, including kappa=0")


def ran(k, matrix, p):
    """Selected nonsingular rows of rank k with signed determinant."""
    pivots, ids, det = {}, [], 1
    for row, r0 in enumerate(matrix):
        r = [x % p for x in r0]
        for j, a in pivots.items():
            h = r[j]
            if h:
                r = [(x-h*y)%p for x, y in zip(r, a)]
        j = next((t for t, v in enumerate(r) if v), None)
        if j is None:
            continue
        det = (det*r[j]*(-1)**sum(i>j for i in pivots))%p
        inv = pow(r[j], -1, p)
        pivots[j] = [x*inv%p for x in r]
        ids.append(row)
        if len(ids) == k:
            return ids, det
    raise ValueError("rank defect")


def uvectors(p, w):
    def phase(x, y):
        return (dot(x, y) - 3*y[1]*(2*y[0]+3*y[1])) % 5
    U = [[pow(w,phase(x,y),p)*pow(5,-1,p)%p for x in G] for y in G]
    require(sum(U[i][i] for i in range(25))%p == p-1, "trace")
    for x, y in product(G, repeat=2):
        a = sum(pow(w,(phase(x,t)-phase(y,t))%5,p) for t in G)
        require((a-25*int(x == y))%p == 0, "unitarity")
    for u, v in [((1,0),Z), ((0,1),Z), (Z,(1,0)), (Z,(0,1))]:
        r, s = cyclic((u, v))
        for x, y in product(G, repeat=2):
            a = phase(add(x,u),y)+dot(v,add(x,u,3))
            b = phase(x,add(y,r,-1))+dot(s,add(y,r,-3))
            require((a-b)%5 == 0, "intertwining")
    return U


def check_vectors(R, U, lam, p):
    for row in R:
        require(all((sum(a*b for a, b in zip(row, t))-lam*x)%p == 0
                    for t, x in zip(U, row)), "kernel member")
    require(any(R[0]), "nonzero")
    if len(R) == 2:
        require(any((x*b-y*a)%p for x, y in zip(*R) for a, b in zip(*R)), "independence")


reps = [u for u in G if u <= add(Z, u, -1)]
pairs = {u: [(index[add(x,u)],index[add(x,u,-1)]) for x in G] for u in reps}


def bmat(v, p):
    return [[v[i]*v[j]%p for i, j in pairs[u]] for u in reps]


def interpolate(M, p):
    # Evaluation points 0, 1, -1. The nontrivial rows invert their Vandermonde.
    iv = (p+1)//2
    C = [[1,0,0],[0,iv,-iv],[-1,iv,iv]]
    return [sum(a[i]*b[j]*M[i][j] for i, j in product(range(3),repeat=2))%p
            for a, b in product(C,repeat=2)]


def equations(R, L, p):
    d = len(R)
    def at(vecs):
        v = [vecs[0]] if d == 1 else [[(a+t*b)%p for a, b in zip(*vecs)] for t in [0,1,-1]]
        return [(w, bmat(w,p)) for w in v]
    xs, ys = at(R), at(L)
    tab = []
    for i, j in product(range(13), repeat=2):
        e = int(i == j)*(1+int(i == 0))
        M = [[(26*sum(a*b for a, b in zip(X[i],Y[j]))
               - e*sum(a*b for a, b in zip(x,y))**2)%p for y, Y in ys] for x, X in xs]
        if d == 1:
            tab.append([M[0][0]])
            continue
        f = interpolate(M,p)
        for u, v in product(range(3), repeat=2):
            g = [0]*25
            for a, b in product(range(3), repeat=2):
                g[(a+u)*5+b+v] = f[3*a+b]
            tab.append(g)
    return tab


@lru_cache(None)
def tables(p):
    require(p in (131,521) and all(p%d for d in range(2,isqrt(p)+1)), "prime")
    w, t = [next(x for x in range(2,p) if pow(x, d, p)==1) for d in (5,13)]
    U = uvectors(p,w)
    rows = []
    for k in range(13):
        lam = pow(t,k,p)
        # Reuse only the recorded row-coordinate convention. Membership and
        # independence are checked here. No use of old.equations or old.minors.
        R, L, _ = old.basis((0,1,3),p,w,lam)
        require(len(R) == len(L) == (1 if k==0 else 2), "dimension")
        check_vectors(R,U,lam,p)
        check_vectors(L,list(zip(*U)),lam,p)
        rows.append(equations(R,L,p))
    return w, t, rows


def audit(o):
    require(set(o) == {"S","p","omega","xi","blocks","trace"}, "header")
    require(o["p"] == 131 and o["S"] == [0,1,3] and o["trace"] == 130, "header values")
    w, t, rows = tables(131)
    require((o["omega"],o["xi"]) == (w,t), "roots")
    require(len(o["blocks"]) == 13, "block count")
    dets = []
    for k, (block, table) in enumerate(zip(o["blocks"],rows)):
        require(set(block) == {"k","row_ids","det"} and block["k"] == k, "block")
        ids = block["row_ids"]
        d = 25 if k else 1
        require(len(set(ids)) == len(ids) == d and all(type(i) is int and 0<=i<len(table)
                                                         for i in ids), "indices")
        _, det = ran(d,[table[j] for j in ids],131)
        require(det == block["det"], "determinant")
        dets.append(det)
    return dets


if __name__ == "__main__":
    symplectic()
    order5()
    source = (BASE / "order13_minors.json").read_text()
    print("recorded minors p=131",audit(json.loads(source)))
    print("independent interpolation p=521",[ran(25 if k else 1,M,521)[1]
                                            for k,M in enumerate(tables(521)[2])])
    for key in ("omega","xi","trace","det","row_ids","S","k"):
        o = json.loads(source)
        b = o["blocks"][2]
        if key == "S":
            o["S"][1] = 2
        elif key in ("k","det"):
            b[key] += 1
        elif key == "row_ids":
            b[key][1] = b[key][0]
        else:
            o[key] += 1
        try:
            audit(o)
        except ValueError as failure:
            print("REJECT",key,"-",failure)
        else:
            raise ArithmeticError(key)
    print("VERIFIED finite section checks")
