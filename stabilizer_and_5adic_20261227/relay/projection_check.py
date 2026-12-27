#!/usr/bin/env python3
"""Exact scalar margins, coordinate contractions and noncommutative trace identities."""
from collections import defaultdict
from copy import deepcopy
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json


def require(ok, label):
    if not ok:
        raise ValueError(label)


def scalar(c, loud=False):
    n = c["dimension"]
    require(type(n) is int and n == 13, "dimension")
    require(all(type(x) is str for k,x in c.items() if k not in ("dimension","windows")),
            "rational text")
    k = Q(1,n)
    target = Q(c["threshold"])
    require(target >= Q(49,625) and target < Q(1,12), "scope")
    d, radius = target-k, n-1/target
    require(4 > 8*radius and 4 > 16*radius, "single and union")
    a,b = Q(13,8), Q(3,40)
    require((2*a-1)**2 > 5 and 5*b == 2-a, "reflection spectrum")
    require((8-3*a-13*b)**2 > radius*(8+3*a*a+13*b*b-2*b*(8-3*a)),
            "parallel case")
    require(4 > radius*(8+Q(8,5)+6+Q(6,5)-Q(1,2)), "noncommuting case")
    top = 9 - 2/radius
    require(top <= Q(5,6), "overlap upper bound")
    shift = Q(c["trace_shift"])
    cap = Q(c["trace_ad_cap"])
    norm = Q(c["norm_a_cap"])
    roots = Q(c["root_sum"])
    err = Q(c["commutator_error"])
    require(shift > 0 and cap >= Q(4,5)+top/2, "trace cross term")
    # tr A^2 <= 42/25 + (141/50) eta + eta^2/2
    require(norm > 0 and norm**2 > Q(42,25)+Q(141,50)*top+top*top/2, "trace norm")
    require(k > Q(27,100)**2 and d < Q(1,25)**2 and
            k-Q(1,25) > Q(19,100)**2 and 0 < roots <= Q(46,100), "root gap")
    require(err*roots**2 > 2*d, "commutator")
    start = Q(0)
    if loud:
        print("d",d,"radius",radius,"eta_cap",top)
    for row in c["windows"]:
        require(all(type(x) is str for x in row), "window format")
        lo, hi, r, excess = map(Q, row)
        require(start == lo and lo < hi <= Q(5,6), "window coverage")
        start = hi
        v = 18 - 4*k - 2*lo
        require(r > 0 and r*r > d-4*k*shift+shift*shift*v, "residual norm")
        require(excess > 0 and (excess+2*k)**2 > d*v, "excess bound")
        lhs = k*(Q(18,5)-hi)-shift*cap-r*norm
        rhs = Q(4,25)+err+Q(8,5)*excess
        require(lhs > rhs, "separation")
        if loud:
            print("eta",lo,hi,"strict lower",lhs,"upper",rhs,"margin",lhs-rhs)
    require(start >= top, "window coverage")


def coord():
    # For a single ordered pair of outcomes, solve the center/relative map
    # and check every coefficient of the four probability contractions.
    pts = list(product(range(5), repeat=2))
    for a, b in product(pts,repeat=2):
        x = [(s+t)*3%5 for s,t in zip(a,b)]
        y = [(s-t)*3%5 for s,t in zip(a,b)]
        n = sum(int(x[i]==0 and y[j]==0) for i,j in product(range(2),repeat=2))
        expected = sum(int(a[i]==b[i]==0) for i in range(2))
        expected += sum(int(a[i]==-b[i]%5 and a[1-i]==b[1-i]) for i in range(2))
        require(n==expected, "probability contraction")
        alpha = int(a[0]==-b[0]%5 and a[1]==b[1])
        beta = int(a[1]==-b[1]%5 and a[0]==b[0])
        joint = int(all((s+t)%5==0 for s,t in zip(a,b)))
        same = int(a==b)
        # coefficient of 4 ||p++||^2
        p4 = sum(int((a[0]-s*b[0])%5==0 and (a[1]-t*b[1])%5==0)
                 for s,t in product((1,-1),repeat=2))
        require(alpha+beta == p4-same-joint, "even part")
    print("625 ordered pairs and 4 coordinate contractions")


# Formal trace polynomials. Cyclic rotation and G^3=3G^2-2G (also F) are
# the only word reductions. X and Y below denote G and F respectively.
class Poly(dict):
    def __add__(self, b):
        c = Poly(self)
        for w, v in b.items():
            c[w] = c.get(w, Q(0))+v
        return c

    def __neg__(self):
        return Poly({w:-a for w,a in self.items()})

    def __sub__(self, b):
        return self + (-b)

    def __mul__(self, b):
        c = Poly()
        for u,x in self.items():
            for v,y in b.items():
                c[u+v] = c.get(u+v,Q(0)) + x*y
        return c

    def __rmul__(self, scalar):
        return Poly({w:scalar*a for w,a in self.items()})


def trace(p):
    out = defaultdict(Q)
    def add_trace(w, v):
        if len(set(w)) <= 1:
            if not w:
                out[""] += 13*v
            else:
                out[""] += ((6 if w[0]=="X" else 4)+2**len(w))*v
            return
        rotations = [w[i:]+w[:i] for i in range(len(w))]
        for r in rotations:
            if r[0] == r[1] == r[2:3]:
                add_trace(r[1:],3*v)
                add_trace(r[2:],-2*v)
                return
        out[min(rotations)] += v
    for w, v in p.items():
        add_trace(w, v)
    return {w:v for w,v in out.items() if v}


def words():
    G, F, unit = Poly(X=Q(1)), Poly(Y=Q(1)), Poly({"":Q(1)})
    P, R = Q(1,2)*(G*G-G), Q(1,2)*(F*F-F)
    eta, u, v, h = G*F, G*R, F*P, P*R
    C = Q(1,2)*(G*F+F*G)
    A = Q(2,5)*(G+F) - P - R - C
    D = G-F
    # A constant c in a trace means c * I/13.
    formula = [D*D-Q(18,13)*unit, A, A*D, A*A]
    expected = [-2*eta, Q(18,65)*unit-eta, Q(4,65)*unit+u-v,
                Q(42,325)*unit-Q(39,50)*eta+Q(13,5)*(u+v)+4*h+Q(1,2)*(eta*eta)]
    for j,(f,g) in enumerate(zip(formula,expected)):
        require(not trace(f-g), "trace identity "+str(j))
    require(bool(trace(A*A-expected[-1]-h)), "trace negative control")
    print("4 trace identities by cyclic noncommutative reduction, altered h coefficient detected")


if __name__ == "__main__":
    cert = json.loads(Path(__file__).with_name("projection.json").read_text())
    coord()
    words()
    scalar(cert,True)
    for label, sub in [("dimension",12), ("threshold","1/13"), ("trace_shift","0"),
                       ("root_sum","1/2"), ("norm_a_cap","2"), ("commutator_error","1/100"),
                       ("windows", [["0","1/2","1/80","1/125"]]),
                       ("windows", [["0","5/6","1/125","1/250"]]),
                       ("windows", [["0","5/6","1","1"]])]:
        bad = deepcopy(cert)
        bad[label] = sub
        try:
            scalar(bad)
        except ValueError as e:
            print("REJECT",label, "-", e)
        else:
            raise RuntimeError("negative control accepted")
    print("VERIFIED projection inequalities")
