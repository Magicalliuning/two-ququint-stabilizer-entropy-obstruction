#!/usr/bin/env python3
"""Order-13 conditional minimum with scaled integer intervals only.

The proof uses the 24 orbits on nonzero Weyl labels under <F,-I>. In each
two-dimensional sector compute the overlaps of a parity basis on those
orbits. There is no call to a double-copy polynomial constructor or a CAS.
"""
from fractions import Fraction
from itertools import product
from math import comb, isqrt
from pathlib import Path
import argparse
import json

ROOT = Path(__file__).resolve().parent
SCALE = 10**180
PLACES = 100


class Invalid(ValueError):
    pass


def check(condition, reason):
    if not condition:
        raise Invalid(reason)


class I:
    """Represents [lo/SCALE,hi/SCALE]."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi
        check(lo <= hi, "empty interval")

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, b):
        b = interval(b)
        return I(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return (-self) + b

    def __mul__(self, b):
        if type(b) is int:
            a, c = self.lo * b, self.hi * b
            return I(min(a, c), max(a, c))
        b = interval(b)
        p = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return I(min(p) // SCALE, -((-max(p)) // SCALE))

    __rmul__ = __mul__

    def __truediv__(self, b):
        if type(b) is int:
            check(b > 0, "nonpositive denominator")
            return I(self.lo // b, -((-self.hi) // b))
        b = interval(b)
        check(b.lo > 0, "unproved invertibility")
        return self * I(SCALE**2 // b.hi, -((-SCALE**2) // b.lo))

    def sq(self):
        x, y = self.lo**2, self.hi**2
        return I(0 if self.lo <= 0 <= self.hi else min(x, y) // SCALE,
                 -((-max(x, y)) // SCALE))

    def sqrt(self):
        check(self.lo >= 0, "invalid square root")
        return I(isqrt(self.lo * SCALE), isqrt(self.hi * SCALE) + 1)

    def absolute(self):
        return I(0 if self.lo <= 0 <= self.hi else min(abs(self.lo), abs(self.hi)),
                 max(abs(self.lo), abs(self.hi)))

    def includes_zero(self):
        return self.lo <= 0 <= self.hi

    def mid(self):
        return Fraction(self.lo + self.hi, 2*SCALE)


def interval(x):
    if isinstance(x, I):
        return x
    if type(x) is int:
        return I(x*SCALE, x*SCALE)
    check(isinstance(x, Fraction), "no floating-point inputs")
    return interval(x.numerator) / x.denominator


class C:
    __slots__ = ("r", "i")

    def __init__(self, r=0, i=0):
        self.r, self.i = interval(r), interval(i)

    def conj(self):
        return C(self.r, -self.i)

    def __neg__(self):
        return C(-self.r, -self.i)

    def __add__(self, z):
        if not isinstance(z, C):
            return C(self.r + z, self.i)
        return C(self.r + z.r, self.i + z.i)

    __radd__ = __add__

    def __sub__(self, z):
        return self + (-z)

    def __mul__(self, z):
        if not isinstance(z, C):
            return C(self.r * z, self.i * z)
        return C(self.r*z.r - self.i*z.i, self.i*z.r + self.r*z.i)

    def __truediv__(self, z):
        return C(self.r/z, self.i/z)

    def sq(self):
        return C(self.r.sq() - self.i.sq(), 2*self.r*self.i)

    def size2(self):
        return self.r.sq() + self.i.sq()

    def zero_possible(self):
        return self.r.includes_zero() and self.i.includes_zero()


def powers(z, n):
    out = [C(1)]
    for _ in range(n-1):
        out.append(out[-1] * z)
    check((out[-1]*z - 1).zero_possible(), "root consistency")
    return out


def roots():
    w = (interval(5).sqrt()-1) / 4
    omega = powers(C(w, (1-w.sq()).sqrt()), 5)
    # P(x)=1+sum_{j=1}^6 (t^j+t^{-j}) with x=t+1/t.
    def sign_at(a):
        b = SCALE
        u, v, total = 2, a, b + a
        for j in range(2, 7):
            u, v = v, a*v - b*b*u
            total = b*total + v
        return total
    lo, hi = 7*SCALE//4, 9*SCALE//5
    check(sign_at(lo) < 0 < sign_at(hi), "root bracket")
    while hi - lo > 1:
        mid = (hi+lo)//2
        if sign_at(mid) < 0:
            lo = mid
        else:
            hi = mid
    check(sign_at(lo) < 0 <= sign_at(hi), "root enclosure")
    c = I(lo, hi) / 2
    xi = powers(C(c, (1-c.sq()).sqrt()), 13)
    return omega, xi


G = list(product(range(5), repeat=2))
IDX = {g: i for i, g in enumerate(G)}
W = list(product(G, repeat=2))
O = (0, 0)


def add(a, b, t=1):
    return ((a[0] + t*b[0]) % 5, (a[1] + t*b[1]) % 5)


def dot(a, b):
    return (a[0]*b[0] + a[1]*b[1]) % 5


def act(p):
    (x, y), (r, s) = p
    return ((-r % 5, -s % 5), ((x+s) % 5, (y+r+3*s) % 5))


def negative(p):
    return tuple(add(O, a, -1) for a in p)


def reps():
    pending = set(W) - {(O, O)}
    out = []
    while pending:
        a = min(pending)
        out.append(a)
        orb = set()
        b = a
        for _ in range(13):
            orb.update((b, negative(b)))
            b = act(b)
        check(a == b and len(orb) == 26 and orb <= pending, "label orbit")
        pending -= orb
    check(len(out) == 24, "orbit count")
    return out


def unitary(omega):
    def phase(x, y):
        return (dot(x, y) - 3*(2*y[0]*y[1]+3*y[1]**2)) % 5
    tr = [phase(x, x) for x in G]
    check([tr.count(j) for j in range(5)] == [1, 6, 6, 6, 6], "trace counts")
    return [[omega[phase(x, y)]/5 for x in G] for y in G]


def matvec(U, v):
    return [sum((a*b for a, b in zip(row, v)), C()) for row in U]


def parity_vector(U, xi, k, parity):
    for seed in G:
        if seed == O and parity == -1:
            continue
        neg = add(O, seed, -1)
        b = [C(int(x == seed) + parity*int(x == neg)) for x in G]
        # Horner evaluation of 13 times the spectral projector.
        v = b
        for _ in range(12):
            v = [x + y*xi[-k % 13] for x, y in zip(b, matvec(U, v))]
        length2 = sum((z.size2() for z in v), interval(0))
        if length2.lo < SCALE // 10**8:
            continue
        v = [z / length2.sqrt() for z in v]
        check(all((x-y*xi[k]).zero_possible() for x, y in zip(matvec(U, v), v)),
              "eigenvector check")
        check((sum(z.size2() for z in v)-1).includes_zero(), "normalization")
        return v
    raise Invalid("parity space not found")


def overlap(left, right, label, omega):
    u, v = label
    return sum((left[IDX[add(x, u)]].conj()*right[IDX[x]]*omega[dot(v, add(x, u, 3))]
                for x in G), C())


def envelope(omega, xi, U, labels, k):
    even = parity_vector(U, xi, k, 1)
    if k == 0:
        return (1 + 26*sum(overlap(even, even, p, omega).size2().sq()
                           for p in labels))/25
    odd = parity_vector(U, xi, k, -1)
    diag = [interval(0) for _ in range(5)]
    a02 = a13 = a24 = a04 = C()
    for label, weight in [((O, O), 1)] + [(p, 26) for p in labels]:
        A = overlap(odd, odd, label, omega)
        B = overlap(even, even, label, omega)
        C0 = overlap(odd, even, label, omega)
        check(A.i.includes_zero() and B.i.includes_zero(), "real overlaps")
        if label == (O, O):
            check(C0.zero_possible(), "orthogonal parities")
        a = A.r.sq()
        b = B.r.sq()
        c = C0.sq()
        h = 2*(A.r*B.r + C0.size2())
        for j, coeff in enumerate((a.sq(), 2*a*h, h.sq()+2*a*b+2*c.size2(), 2*h*b, b.sq())):
            diag[j] = diag[j] + weight*coeff
        a02 = a02 - c*(2*weight*a)
        a13 = a13 - c*(2*weight*h)
        a24 = a24 - c*(2*weight*b)
        a04 = a04 + c.sq()*weight
    diag = [x / 25 for x in diag]
    a02, a13, a24, a04 = [z / 25 for z in (a02, a13, a24, a04)]
    mag = a13.size2().sqrt()
    check(mag.lo > 0, "phase pivot")
    J = a04 * (a13.conj() / mag).sq()
    B = J.r
    check(B.lo > 0, "convexity")
    # The l1 norm bounds |z| without squaring a tiny enclosure into the
    # resolution floor of the fixed-point representation.
    E = 2*(J.i.absolute() + a02.r.absolute() + a02.i.absolute()
           + a24.r.absolute() + a24.i.absolute())
    check(10**140*E.hi < SCALE, "angular remainder")
    diag[2] = diag[2] - 2*B - mag.sq()/(4*B)
    return diag, E, mag, B


def split(coeffs):
    a, b = [coeffs[0]], [coeffs[-1]]
    while len(coeffs) > 1:
        coeffs = [(x+y)/2 for x, y in zip(coeffs, coeffs[1:])]
        a.append(coeffs[0])
        b.append(coeffs[-1])
    return a, b[::-1]


def bernstein(coeffs, depth=0):
    if min(x.lo for x in coeffs) > 0:
        return (1, depth)
    check(depth < 240 and min(coeffs[0].lo, coeffs[-1].lo) > 0, "Bernstein lower")
    left, right = split(coeffs)
    a, b = bernstein(left, depth+1)
    c, d = bernstein(right, depth+1)
    return (a+c, max(b, d))


def lower(data, candidate):
    L = interval(candidate)
    check(data[0].lo > L.hi, "simple sector")
    return [list(bernstein([x/comb(4, i) - L - err for i, x in enumerate(diag)]))
            for diag, err, _, _ in data[1:]]


def value(block, t):
    diag, err, mag, B = block
    check(mag.hi < 4*B.lo, "attainable cosine")
    t = interval(t)
    check(0 < t.lo and t.hi < SCALE, "witness t")
    s = 1-t
    val = diag[0]
    y = t
    for coeff in diag[1:]:
        val = val*s + coeff*y
        y = y*t
    return I(val.lo - err.hi, val.hi + err.hi)


def generate(data):
    d = [a.mid() for a in data[2][0]]
    def derivative(t):
        return sum(((j+1)*d[j+1]-(4-j)*d[j])*t**j*(1-t)**(3-j) for j in range(4))
    lo, hi = Fraction(1, 10), Fraction(2, 5)
    check(derivative(lo) < 0 < derivative(hi), "search bracket")
    for _ in range(225):
        t = (lo+hi)/2
        if derivative(t) > 0:
            hi = t
        else:
            lo = t
    den = 10**PLACES
    a = value(data[2], lo).lo * den // SCALE
    return dict(k=2, t=str(lo), den=den, num=a, counts=lower(data, Fraction(a, den)))


def verify(data, cert, places=PLACES):
    check(set(cert) == {"k", "t", "den", "num", "counts"}, "fields")
    check(all(type(cert[j]) is int for j in ("k", "den", "num")), "integers")
    k, a, den = cert["k"], cert["num"], cert["den"]
    check(1 <= k < 13 and den == 10**places and a*200 > den*17, "target range")
    check(type(cert["t"]) is str, "witness format")
    t = Fraction(cert["t"])
    y = value(data[k], t)
    check(a*SCALE < y.lo*den and y.hi*den < (a+1)*SCALE, "witness bracket")
    counts = lower(data, Fraction(a, den))
    check(counts == cert["counts"], "subdivision counts")
    return a


def run():
    cli = argparse.ArgumentParser()
    cli.add_argument("--generate", action="store_true")
    cli.add_argument("--tamper", action="store_true")
    args = cli.parse_args()
    omega, xi = roots()
    U, labels = unitary(omega), reps()
    data = [envelope(omega, xi, U, labels, k) for k in range(13)]
    print("13 sectors, 24 label orbits, scale 10^180", flush=True)
    base = json.loads((ROOT / "base/purity13_certificate.json").read_text())
    verify(data, base, 55)
    print("original 55-place witness and Bernstein counts verified", flush=True)
    path = ROOT / "interval13.json"
    if args.generate:
        obj = generate(data)
        path.write_text(json.dumps(obj, indent=2) + "\n")
    cert = json.loads(path.read_text())
    a = verify(data, cert)
    print("strict lower 0."+str(a).zfill(PLACES))
    print("strict upper 0."+str(a+1).zfill(PLACES))
    print("counts", cert["counts"])
    if args.tamper:
        for name, patch in (("upper moved down", {"num": a-1}),
                            ("lower moved up", {"num": a+1}),
                            ("denominator", {"den": 10**99}),
                            ("witness", {"t": "1/2"}),
                            ("wrong sector", {"k": 1}),
                            ("counts", {"counts": [[1, 0]]*12})):
            try:
                verify(data, cert | patch)
            except Invalid as failure:
                print("REJECT", name, "-", failure)
            else:
                raise ArithmeticError(name)
        try:
            lower(data, Fraction(a+1, cert["den"]))
        except Invalid as failure:
            print("REJECT false strict lower directly -", failure)
        else:
            raise ArithmeticError("bad lower bound")
    print("VERIFIED integer interval proof")


if __name__ == "__main__":
    run()
