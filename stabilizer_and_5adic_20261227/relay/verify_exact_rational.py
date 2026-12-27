#!/usr/bin/env python3
"""Replay all four order-three certificates from the compressed JSON files.
No arithmetic over floats. Run this at the package root with Python >= 3.10.
Uses the original integer polynomial constructors from the frozen base/ snapshot.
The normalisation, target comparison, parsing and on-disk negative controls are new.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import factorial, prod
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import gzip
import json
import sys

if not __debug__:
    raise RuntimeError("Run without -O so the original checks are active")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "base"))
import check3 as core
from check_bound import purity676


class Rejected(ValueError):
    pass


def demand(condition, message):
    if not condition:
        raise Rejected(message)


def bad_number(_):
    raise Rejected("noninteger token")


def distinct(items):
    out = {}
    for k, v in items:
        demand(k not in out, "duplicate field")
        out[k] = v
    return out


def only_int(x):
    if type(x) is list:
        for y in x:
            only_int(y)
    else:
        demand(type(x) is int, "integer required")


def load(path):
    with gzip.open(path, "rt", encoding="utf-8") as src:
        obj = json.load(src, parse_float=bad_number, parse_constant=bad_number,
                        object_pairs_hook=distinct)
    demand(type(obj) is dict, "object required")
    for a in obj.values():
        only_int(a)
    return obj


def monomial(a, length, n):
    return type(a) is list and len(a) == length and all(0 <= j < n for j in a)


def validate(o, family, n):
    ideal = family == "zauner"
    keys = {"n", "D", "h", "squares"} if ideal else {"n", "D", "t", "target", "squares"}
    demand(set(o) == keys, "fields")
    demand(o["n"] == n and n in (8, 9), "sector")
    demand(o["D"] == 2**(32 if ideal else 40), "denominator")
    if ideal:
        for u, v, i, j, z in o["h"]:
            demand(monomial(u, 2, 5) and monomial(v, 2, 5), "Weyl coordinate")
            demand(monomial(i, 2, n) and monomial(j, 2, n), "multiplier monomial")
            demand(len(z) == 2, "multiplier coefficient")
    else:
        demand(o["t"] == 4, "degree")
        demand(o["target"] == {8: 79000000, 9: 76960000}[n], "claimed target")
    for weight, rows in o["squares"]:
        demand(weight > 0, "positive weight")
        demand(bool(rows), "empty block")
        a, width = len(rows[0][0]), len(rows[0][2])
        demand(0 <= a <= 4 and width > 0, "block shape")
        for i, j, cs in rows:
            demand(monomial(i, a, n) and monomial(j, 4-a, n), "square monomial")
            demand(len(cs) == width and all(len(z) == 2 for z in cs), "factor width")
            if n == 9:
                demand(all(z[1] == 0 for z in cs), "real factor")


@lru_cache(None)
def norms(n):
    # L / b_I is integral for L = 24 * 3**4.
    return {i: prod(factorial(v) for v in Counter(i).values()) * 3**i.count(8)
            for i in combinations_with_replacement(range(n), 4)}


@lru_cache(None)
def purity(n):
    return purity676(n)


def residual(o, family, n):
    """Return E, number of squared forms, averaging count and table size."""
    powers = norms(n)
    D = o["D"]
    ideal = family == "zauner"
    raw = core.poly()
    if ideal:
        core.idealpart(raw, n, D, o["h"])
    count = core.gram(raw, n, o["squares"], -1 if ideal else 1)
    table = core.poly()
    rotations = 0
    for r, b in product(range(8), range(2)):
        ix = {i: tuple(sorted((r + 5**b * j) % 8 if j < 8 else 8 for j in i))
              for i in powers}
        for swap in ((b,) if n == 8 else (0, 1)):
            rotations += 1
            for (i, j), (a, c) in raw.items():
                k = (ix[j], ix[i]) if swap else (ix[i], ix[j])
                t = table[k]
                t[0] += a
                t[1] += c
    demand(rotations == (16 if n == 8 else 32), "group order")
    den = 2 * rotations * D * D
    target = Fraction(-1) if ideal else Fraction(o["target"], 10**9)
    scale = 1 if ideal else 676 * target.denominator
    if not ideal:
        for z in table.values():
            z[0] *= scale
            z[1] *= scale
        for item, (a, c) in purity(n).items():
            z = table[item]
            z[0] -= a * den * target.denominator
            z[1] -= c * den * target.denominator
    den *= scale
    L = 24 * 3**4
    for i, h in powers.items():
        demand(L % h == 0, "multinomial")
        table[i, i][0] += (den // target.denominator) * target.numerator * (L // h)
    numerator = 0
    for (i, j), (a, b) in table.items():
        demand(tuple(table.get((j, i), (0, 0))) == (a-b, -b), "Hermitian symmetry")
        numerator += ((a-b)*a + b*b) * powers[i] * powers[j]
    return Fraction(numerator, (den * L)**2), count, rotations, len(table)


def verify(path, family, n):
    o = load(path)
    validate(o, family, n)
    e, count, navg, size = residual(o, family, n)
    limit = Fraction(1, {8: 10000, 9: 100}[n] if family == "zauner" else 10**10)
    demand(e < limit, "residual exceeds threshold")
    return e, count, navg, size


def mutants(o, family, n):
    o["n"] = 17 - n
    yield "n", "sector"
    o["n"] = n
    o["D"] += 1
    yield "D", "denominator"
    o["D"] -= 1
    block = o["squares"][0]
    block[0] *= -1
    yield "weight-sign", "positive weight"
    block[0] *= -1
    row = block[1][0]
    mono = row[0] or row[1]
    keep = mono[0]
    mono[0] = n
    yield "index", "square monomial"
    mono[0] = keep
    c = row[2][0]
    c[0] += o["D"] * 10**6
    yield "factor", "residual exceeds threshold"
    c[0] -= o["D"] * 10**6
    if family == "zauner":
        c = o["h"][0][-1]
        c[0] += o["D"] * 10**6
        yield "multiplier", "residual exceeds threshold"
        c[0] -= o["D"] * 10**6
    else:
        o["target"] += 10**6
        yield "target", "claimed target"
        o["target"] -= 10**6
    block[0] = True
    yield "boolean", "integer required"


def negative_controls(path, family, n):
    # Rewrite actual compressed bytes under a private temporary directory, then
    # parse each mutant from disk. No digest check may short-circuit the proof.
    obj = load(path)
    with TemporaryDirectory(dir=HERE) as folder:
        altered = Path(folder) / path.name
        for kind, expected in mutants(obj, family, n):
            bs = json.dumps(obj, separators=(",", ":")).encode("ascii")
            altered.write_bytes(gzip.compress(bs, compresslevel=1, mtime=0))
            try:
                verify(altered, family, n)
            except Rejected as exc:
                demand(str(exc) == expected, "unexpected rejection reason")
                print("REJECT", path.name, kind, "-", exc, flush=True)
            else:
                raise RuntimeError("Accepted altered input " + kind)
            if kind == "target":
                demand(residual(load(altered), family, n)[0] >= Fraction(1, 10**10),
                       "changed target escaped arithmetic negative control")
                print("REJECT", path.name, "target by arithmetic alone", flush=True)
    # A valid empty sum of squares and no multipliers represent the zero
    # polynomial. Check E = dim Sym^4, not merely a parser error.
    empty = {"D": obj["D"], "h": [], "squares": []}
    e = residual(empty, "zauner", n)[0]
    demand(e == len(norms(n)), "zero-polynomial control")
    print("CONTROL", path.name, "zero polynomial E =", e, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--tamper", action="store_true")
    cli.add_argument("--directory", type=Path, default=HERE / "base")
    args = cli.parse_args()
    for family, n in product(("zauner", "bound"), (8, 9)):
        path = args.directory / f"{family}{n}.json.gz"
        e, squares, avg, size = verify(path, family, n)
        print(path.name, "squares", squares, "avg", avg, "entries", size, "E", e, flush=True)
        if args.tamper:
            negative_controls(path, family, n)
    print("VERIFIED all four exact inequalities")
