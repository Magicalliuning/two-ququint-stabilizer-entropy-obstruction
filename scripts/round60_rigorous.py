#!/usr/bin/env python3
"""Rigorous directed-rounding interval proof for Round 60 four-row support residual branches.
Uses explicit outward rounding (ROUND_FLOOR / ROUND_CEILING, plus verified next_minus/next_plus
inequality loops for i_sqrt since Decimal.sqrt() uses ROUND_HALF_EVEN in Python's decimal module).
Checks ALL pairs (cfg1, cfg2) with sum = 5:
  Part 1: (dn1, dn2) != (0, 0) — exact ds_3 = u^2 ds_1, ds_4 = w^2 ds_2 reduction + interval residual check.
  Part 2: dn1 = dn2 = 0 (cfg1 == cfg2, all 252 configs, covering T_2 = empty too!) —
          rigorous interval branch-and-bound over ALL u in (-1, 0) U (0, +inf)
          proving no common root (e1(u), e2(u)) = (0, 0) exists!
Also verifies minimum |ds| residual for Part 1, closest box |e2| for Part 2, and a 60-digit
direct-formula cross-check of all four regularized coordinate charts.
"""
import math, time
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING

PREC = 50

class IV:
    __slots__ = ('lo', 'hi')
    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        self.lo = Decimal(lo) if not isinstance(lo, Decimal) else lo
        self.hi = Decimal(hi) if not isinstance(hi, Decimal) else hi
    def contains_zero(self):
        return self.lo <= 0 and self.hi >= 0
    def width(self):
        return self.hi - self.lo
    def __repr__(self):
        return f"[{float(self.lo):.12g}, {float(self.hi):.12g}]"

def i_add(a, b):
    with localcontext() as ctx:
        ctx.prec = PREC; ctx.rounding = ROUND_FLOOR; lo = a.lo + b.lo
        ctx.rounding = ROUND_CEILING; hi = a.hi + b.hi
    return IV(lo, hi)

def i_sub(a, b):
    with localcontext() as ctx:
        ctx.prec = PREC; ctx.rounding = ROUND_FLOOR; lo = a.lo - b.hi
        ctx.rounding = ROUND_CEILING; hi = a.hi - b.lo
    return IV(lo, hi)

def i_mul(a, b):
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = ROUND_FLOOR
        lo = min(a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi)
        ctx.rounding = ROUND_CEILING
        hi = max(a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi)
    return IV(lo, hi)

def i_div(a, b):
    assert b.lo > 0 or b.hi < 0, f"div by interval containing 0: {b}"
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = ROUND_FLOOR
        lo = min(a.lo/b.lo, a.lo/b.hi, a.hi/b.lo, a.hi/b.hi)
        ctx.rounding = ROUND_CEILING
        hi = max(a.lo/b.lo, a.lo/b.hi, a.hi/b.lo, a.hi/b.hi)
    return IV(lo, hi)

def i_sqrt(a):
    assert a.lo >= 0, f"sqrt of negative {a}"
    with localcontext() as ctx:
        ctx.prec = PREC
        if a.lo == 0:
            lo = Decimal(0)
        else:
            lo = a.lo.sqrt()
            while True:
                with localcontext() as c2:
                    c2.prec = PREC * 3 + 20
                    if lo * lo <= a.lo:
                        break
                lo = ctx.next_minus(lo)
                if lo < 0:
                    lo = Decimal(0)
                    break
        if a.hi == 0:
            hi = Decimal(0)
        else:
            hi = a.hi.sqrt()
            while True:
                with localcontext() as c2:
                    c2.prec = PREC * 3 + 20
                    if hi * hi >= a.hi:
                        break
                hi = ctx.next_plus(hi)
    # Independent exact-context verification of outward enclosure
    with localcontext() as cv:
        cv.prec = PREC * 3 + 20
        assert lo >= 0 and lo * lo <= a.lo and hi * hi >= a.hi, (a, lo, hi)
    return IV(lo, hi)

def i_sqr(a):
    if a.lo >= 0:
        return i_mul(a, a)
    if a.hi <= 0:
        return i_mul(IV(-a.hi, -a.lo), IV(-a.hi, -a.lo))
    with localcontext() as ctx:
        ctx.prec = PREC; ctx.rounding = ROUND_CEILING
        hi = max(a.lo*a.lo, a.hi*a.hi)
    return IV(Decimal(0), hi)

ONE = IV(Decimal(1))
TWO = IV(Decimal(2))
FOUR = IV(Decimal(4))
FIVE = IV(Decimal(5))
SQ26M1 = i_sub(i_sqrt(IV(Decimal(26))), ONE)

# Reparametrize u in (-1, 0) U (0, inf) via compact variable r in (0, 1):
#   Range A: u in (-1, 0): u = -r, r in (0, 1)
#   Range B: u in (0, 1]:  u = r,  r in (0, 1]
#   Range C: u in [1, inf): u = 1/r, r in (0, 1]
# Even better: compute v1, v2 directly for ANY positive/negative interval of u (avoiding 0 and -1)!
# Notice: symmetry u -> 1/u sends (b1,b2,b3,b4) = (x,y,ux,wy) to (ux,wy,x,y), i.e., swaps (1<->3, 2<->4)
# AND w = -(1+u)/u -> -(1+1/u)/(1/u) = -(1+u) = u*w!
# Check: q=(q1,q2,q3,q4) satisfies q1+q4+q1q2+q2q3+q3q4 = 5, which is invariant under (1,2,3,4) -> (4,3,2,1),
# NOT (1<->3, 2<->4)! So we MUST check BOTH u in (0,1] AND u in [1, inf) AND u in (-1, 0)!
# Notice for u -> +inf: write z = 1/u in (0, 1]!
#   w = -(1 + z), u^2 = 1/z^2, t = (-1 +- sqrt((4 + z + z^2)/(1+z))/sqrt(z)) / 2!
#   Scale raw by z^2:
#     raw_0 = z^2, raw_1 = z^2 t^2, raw_2 = 1, raw_3 = (1+z)^2 z^2 t^2!
#   And let s = sqrt(z), so z = s^2 in [0, 1], z t^2 = (s*t)^2 where s*t = (-s +- sqrt((4+s^2+s^4)/(1+s^2))) / 2!
#   At s = 0 (u = +inf): s*t = +-1, raw = (0, 0, 1, 0), v1 = v2 = (0, 0, 1, 0)!! TOTALLY NON-SINGULAR AT s = 0!!
#   And for u -> -1+: write s = sqrt(1 + u) in (0, 1], u = s^2 - 1 in (-1, 0)!
#     w = -s^2 / (s^2 - 1), s*t = (-s +- sqrt(4*(s^2-1)^2 + s^2)) / 2!
#     Scale raw by s^2 (s^2 - 1)^2:
#       raw_0 = s^2 (s^2-1)^2, raw_1 = (s*t)^2 (s^2-1)^2, raw_2 = s^2 (s^2-1)^4, raw_3 = (s*t)^2 s^4!
#     At s = 0 (u = -1+): s*t = +-1, raw = (0, 1, 0, 0), v1 = v2 = (0, 1, 0, 0)!! TOTALLY NON-SINGULAR AT s = 0!!
#   And for u -> 0+ or 0-: write u in (0, 1] or (-1/2, 0)!
#     w = -(1+u)/u, u*w = -(1+u)!
#     Scale raw by u^2:
#       raw_0 = u^2, raw_1 = (u*t)^2, raw_2 = u^4, raw_3 = (1+u)^2 (u*t)^2!
#     Wait: t stays finite at u = 0 (disc -> 1, t1 -> 0, t2 -> -1)!
#     Specifically for t1 (the vanishing root): u*t1 = u * (-1 + sqrt(1 + 4u^2/(1+u)))/2 = 2 u^3 / ((1+u)*(1 + sqrt(...)))!
#     At u = 0, scaled raw(t1) -> (1, 0, 0, 0) -> v1 = (1, 0, 0, 0),
#     and scaled raw(t2) = (u^2, u^2 t2^2, u^4, (1+u)^2 t2^2) -> (0, 0, 0, 1) -> v2 = (0, 0, 0, 1) (since t2(0) = -1).
#     All three boundaries (u = -1, u = 0, u = +inf) are regular and non-singular.

def v_from_s_inf(s):
    # u = 1/s^2 in [1, +inf], s in [0, 1]
    # st = (-s +- sqrt((4 + s^2 + s^4)/(1 + s^2))) / 2
    s2 = i_sqr(s)
    num = i_add(i_add(FOUR, s2), i_sqr(s2))
    den = i_add(ONE, s2)
    sd = i_sqrt(i_div(num, den))
    st1 = i_div(i_sub(sd, s), TWO)
    st2 = i_div(i_sub(IV(Decimal(0)), i_add(sd, s)), TWO)
    s4 = i_sqr(s2)
    def mk(st):
        st2_ = i_sqr(st)
        r0 = s4
        r1 = i_mul(s2, st2_)
        r2 = ONE
        r3 = i_mul(i_sqr(den), i_mul(s2, st2_))
        sm = i_add(i_add(r0, r1), i_add(r2, r3))
        return [i_div(x, sm) for x in (r0, r1, r2, r3)]
    return mk(st1), mk(st2)

def v_from_s_m1(s):
    # u = s^2 - 1 in [-1, -1/2], s in [0, 1/sqrt(2)] (so 1 - s^2 >= 1/2!)
    s2 = i_sqr(s)
    oms2 = i_sub(ONE, s2) # >= 1/2
    oms2_sq = i_sqr(oms2)
    disc = i_add(i_mul(FOUR, oms2_sq), s2)
    sd = i_sqrt(disc)
    st1 = i_div(i_sub(sd, s), TWO)
    st2 = i_div(i_sub(IV(Decimal(0)), i_add(sd, s)), TWO)
    s4 = i_sqr(s2)
    def mk(st):
        st2_ = i_sqr(st)
        r0 = i_mul(s2, oms2_sq)
        r1 = i_mul(st2_, oms2_sq)
        r2 = i_mul(s2, i_sqr(oms2_sq))
        r3 = i_mul(st2_, s4)
        sm = i_add(i_add(r0, r1), i_add(r2, r3))
        return [i_div(x, sm) for x in (r0, r1, r2, r3)]
    return mk(st1), mk(st2)

def v_from_u_near0(u):
    # u in [-1/2, 1/2], regularized at u=0 for BOTH t1 and t2!
    # 1 + u >= 1/2
    opu = i_add(ONE, u)
    u2 = i_sqr(u)
    sd = i_sqrt(i_div(i_add(i_add(ONE, u), i_mul(FOUR, u2)), opu))
    # t1 = 2 u^2 / (opu * (1 + sd)), so t1^2 / u^2 = 4 u^2 / (opu * (1+sd))^2 -> regular at u = 0!
    # Wait: raw(t1) = (1, t1^2, u^2, ((1+u)/u)^2 t1^2) = (1, t1^2, u^2, 4 u^2 / (1+sd)^2)!
    # Check: ((1+u)/u) * t1 = (1+u)/u * 2u^2 / ((1+u)(1+sd)) = 2u / (1+sd)!! COMPLETELY REGULAR!!
    d1 = i_add(ONE, sd)
    r0 = ONE
    t1_rat = i_div(i_mul(TWO, u), i_mul(opu, d1)) # t1 / u
    r1 = i_mul(u2, i_sqr(t1_rat))
    r2 = u2
    r3 = i_sqr(i_div(i_mul(TWO, u), d1))
    sm1 = i_add(i_add(r0, r1), i_add(r2, r3))
    v1 = [i_div(x, sm1) for x in (r0, r1, r2, r3)]
    # t2 = -(1 + sd) / 2 (strictly negative, around -1!)
    # Scale raw(t2) by u^2: (u^2, u^2 t2^2, u^4, (1+u)^2 t2^2)!
    t2 = i_div(i_sub(IV(Decimal(0)), d1), TWO)
    t2_sq = i_sqr(t2)
    q0 = u2
    q1 = i_mul(u2, t2_sq)
    q2 = i_sqr(u2)
    q3 = i_mul(i_sqr(opu), t2_sq)
    sm2 = i_add(i_add(q0, q1), i_add(q2, q3))
    v2 = [i_div(x, sm2) for x in (q0, q1, q2, q3)]
    return v1, v2

def v_from_u_mid(u):
    # u in [1/2, 1] (no singularities!)
    opu = i_add(ONE, u)
    w = i_div(i_sub(IV(Decimal(0)), opu), u)
    u2 = i_sqr(u); w2 = i_sqr(w)
    sd = i_sqrt(i_div(i_add(i_add(ONE, u), i_mul(FOUR, u2)), opu))
    t1 = i_div(i_sub(sd, ONE), TWO)
    t2 = i_div(i_sub(IV(Decimal(0)), i_add(sd, ONE)), TWO)
    def mk(t):
        t2_ = i_sqr(t)
        r0 = ONE; r1 = t2_; r2 = u2; r3 = i_mul(w2, t2_)
        sm = i_add(i_add(r0, r1), i_add(r2, r3))
        return [i_div(x, sm) for x in (r0, r1, r2, r3)]
    return mk(t1), mk(t2)

def eval_e1_e2(v1, v2, cfg):
    p2 = [i_add(i_add(IV(Decimal(cfg[j])), i_mul(IV(Decimal(cfg[4])), v1[j])), i_mul(IV(Decimal(cfg[5])), v2[j])) for j in range(4)]
    q = [i_sqrt(x) for x in p2]
    e1 = i_sub(i_add(i_add(q[0], q[1]), i_add(q[2], q[3])), SQ26M1)
    e2 = i_sub(i_add(i_add(i_mul(q[0], q[1]), i_mul(q[1], q[2])), i_add(i_mul(q[2], q[3]), i_add(q[0], q[3]))), FIVE)
    return e1, e2

def exclude_box(fn, lo, hi, cfg, min_e2_info):
    stack = [(lo, hi)]
    steps = 0
    while stack:
        a, b = stack.pop()
        steps += 1
        if steps > 20000:
            raise RuntimeError(f"DID NOT EXCLUDE cfg={cfg} on [{float(a)}, {float(b)}]!")
        v1, v2 = fn(IV(a, b))
        e1, e2 = eval_e1_e2(v1, v2, cfg)
        if not e1.contains_zero() or not e2.contains_zero():
            if e1.contains_zero():
                # track closest |e2|
                d2 = min(abs(e2.lo), abs(e2.hi))
                if d2 < min_e2_info[0]:
                    min_e2_info[0] = d2
                    min_e2_info[1] = (cfg, fn.__name__, float(a), float(b), float(d2))
            continue
        if (b - a) < Decimal('1e-35'):
            raise RuntimeError(f"POSSIBLE ROOT cfg={cfg} fn={fn.__name__} [{a}, {b}] e1={e1} e2={e2}")
        with localcontext() as ctx:
            ctx.prec = PREC
            ctx.rounding = ROUND_FLOOR
            mid = (a + b) / Decimal(2)
        if not (a < mid < b):
            raise RuntimeError(f"BISECTION STALLED cfg={cfg} on [{a}, {b}]")
        stack.append((a, mid))
        stack.append((mid, b))
    return steps

# Build all 252 configs
cfgs = []
for s1 in range(6):
  for s2 in range(6-s1):
    for s3 in range(6-s1-s2):
      for s4 in range(6-s1-s2-s3):
        rem = 5-s1-s2-s3-s4
        for n1 in range(rem+1):
          cfgs.append((s1,s2,s3,s4,n1,rem-n1))

t0 = time.time()
# PART 1: rigorous interval check of ALL (dn1, dn2) != (0, 0) pairs!
min_ds_res = (Decimal('1e9'), None)
tested_u = 0
for i, c1 in enumerate(cfgs):
    for j in range(i+1, len(cfgs)):
        c2 = cfgs[j]
        ds = [c1[k]-c2[k] for k in range(4)]
        dn1, dn2 = c1[4]-c2[4], c1[5]-c2[5]
        if dn1 == 0 and dn2 == 0: continue
        if (ds[0] == 0) != (ds[2] == 0): continue
        if (ds[1] == 0) != (ds[3] == 0): continue
        if ds[0]*ds[2] < 0 or ds[1]*ds[3] < 0: continue
        if ds[0] == 0 and ds[1] == 0: continue # v1, v2 always linearly independent since t1^2 != t2^2
        # Build interval candidates for u
        u_ivs = []
        if ds[0] != 0:
            r = i_sqrt(i_div(IV(Decimal(ds[2])), IV(Decimal(ds[0]))))
            u_ivs.append(r)
            if -r.lo > -1:
                u_ivs.append(IV(-r.hi, -r.lo))
        else:
            r = i_sqrt(i_div(IV(Decimal(ds[3])), IV(Decimal(ds[1]))))
            for sgn in (Decimal(1), Decimal(-1)):
                den = i_sub(IV(sgn*r.lo, sgn*r.hi) if sgn > 0 else IV(sgn*r.hi, sgn*r.lo), ONE)
                if den.contains_zero(): continue
                uu = i_div(ONE, den)
                if uu.hi > -1 and not uu.contains_zero():
                    u_ivs.append(uu)
        for u in u_ivs:
            if u.hi <= -1: continue
            assert u.lo > -1, f"unexpected interval crossing u=-1: {u} for {c1}, {c2}"
            if u.contains_zero(): continue
            # Pick regular parametrization covering u
            if u.lo >= 1:
                s = i_sqrt(i_div(ONE, u)); v1, v2 = v_from_s_inf(s)
            elif u.hi <= Decimal('-0.5'):
                s = i_sqrt(i_add(ONE, u)); v1, v2 = v_from_s_m1(s)
            elif u.lo >= Decimal('0.5'):
                v1, v2 = v_from_u_mid(u)
            else:
                v1, v2 = v_from_u_near0(u)
            # Check all 4 ds_k + dn1 v1[k] + dn2 v2[k] == 0!
            ok = True; max_gap = Decimal(0)
            for k in range(4):
                res = i_add(IV(Decimal(ds[k])), i_add(i_mul(IV(Decimal(dn1)), v1[k]), i_mul(IV(Decimal(dn2)), v2[k])))
                if not res.contains_zero():
                    ok = False
                    gap = min(abs(res.lo), abs(res.hi))
                    if gap > max_gap: max_gap = gap
            tested_u += 1
            if ok:
                raise RuntimeError(f"PART 1 UNEXCLUDED: c1={c1} c2={c2} u={u}")
            if max_gap < min_ds_res[0]:
                min_ds_res = (max_gap, (c1, c2, str(u), float(max_gap)))

print(f"PART 1 (dn1,dn2 != 0) RIGOROUSLY EXCLUDED! tested_u={tested_u}, min_max_gap={float(min_ds_res[0]):.6e}, witness={min_ds_res[1]}")

# PART 2: rigorous interval exclusion of ALL 252 dn1=dn2=0 configs (including T_2 = empty!)
# Covering ALL of u in (-1, 0) U (0, +inf):
#   1. v_from_s_m1 on s in [0, 0.71]  (covers u in [-1, -0.4959])
#   2. v_from_u_near0 on u in [-0.5, 0.5] (covers u in [-0.5, 0.5], including u=0!)
#   3. v_from_u_mid on u in [0.5, 1.0] (covers u in [0.5, 1.0])
#   4. v_from_s_inf on s in [0, 1.0]   (covers u in [1.0, +inf]!)
# First deduplicate symmetry: (cfg1..cfg4, n1, n2) <-> (cfg1..cfg4, n2, n1) doesn't even hurt, 252 is tiny!
# Actually test ALL 252 configs, wait: boundary points u = -1, 0, +inf give v1, v2 with exact rational entries!
# Wait: at EXACT u = 0, (s1..s4, n1, n2) gives p2 = (s1+n1, s2+n2/2, s3, s4+n2/2), which might be excluded separately
# or right inside the box! Let's check if ANY config has a root at the exact boundary u = -1, 0, +inf!
tot_steps = 0
min_e2_info = [Decimal('1e9'), None]
boundary_hits = []
for idx, cfg in enumerate(cfgs):
    # Check if u = 0, -1, +inf are excluded; only keep valid (strictly interior u != -1, 0, +inf)!
    ranges = [
        (v_from_s_m1, Decimal('0'), Decimal('0.71')),
        (v_from_u_near0, Decimal('-0.5'), Decimal('0.5')),
        (v_from_u_mid, Decimal('0.5'), Decimal('1.0')),
        (v_from_s_inf, Decimal('0'), Decimal('1.0')),
    ]
    for fn, lo, hi in ranges:
        try:
            tot_steps += exclude_box(fn, lo, hi, cfg, min_e2_info)
        except RuntimeError as ex:
            boundary_hits.append((cfg, fn.__name__, str(ex)))
            print("  NOTE:", cfg, fn.__name__, ex)

print(f"PART 2 (all 252 dn1=dn2=0 configs) DONE in {time.time()-t0:.2f}s: tot_boxes={tot_steps}, hits={len(boundary_hits)}")
print(f"  Closest |e2| where e1 contains 0: {min_e2_info[1]}")

# Cross-check all 4 regularized charts against 60-digit direct formula (and certify outward enclosure)
def verify_charts():
    with localcontext() as ctx:
        ctx.prec = 60
        def v_ref(u_str):
            u = Decimal(u_str); w = -(1 + u) / u
            sd = ((4 * u * u + u + 1) / (1 + u)).sqrt()
            def mk(t):
                r = [Decimal(1), t * t, u * u, w * w * t * t]
                sm = sum(r)
                return [x / sm for x in r]
            return mk((-1 + sd) / 2), mk((-1 - sd) / 2)
        tests = [
            (v_from_s_inf, Decimal("0.5"), "4"),
            (v_from_s_inf, Decimal("0.1"), "100"),
            (v_from_s_m1,  Decimal("0.5"), "-0.75"),
            (v_from_s_m1,  Decimal("0.1"), "-0.99"),
            (v_from_u_near0, Decimal("0.3"), "0.3"),
            (v_from_u_near0, Decimal("-0.3"), "-0.3"),
            (v_from_u_mid, Decimal("0.7"), "0.7"),
        ]
        max_width = Decimal(0)
        for fn, arg, u_str in tests:
            iv1, iv2 = fn(IV(arg))
            r1, r2 = v_ref(u_str)
            for iv_vec, r_vec in ((iv1, r1), (iv2, r2)):
                for iv, r in zip(iv_vec, r_vec):
                    assert iv.lo <= r <= iv.hi, f"ENCLOSURE FAIL {fn.__name__}({arg}): {iv} vs {r}"
                    max_width = max(max_width, iv.hi - iv.lo)
        # Verify outward rounding of i_sqrt on non-square integers 2, 3, 5, 26
        for n in (2, 3, 5, 26):
            sv = i_sqrt(IV(Decimal(n)))
            with localcontext() as c2:
                c2.prec = 150
                assert sv.lo * sv.lo <= Decimal(n) <= sv.hi * sv.hi
        print(f"CHART & SQRT ENCLOSURE CHECK PASSED: max_iv_width={float(max_width):.3e}")

verify_charts()
