#!/usr/bin/env python3
"""Standalone local verifier for Paper 04 data artifacts (Python stdlib only).

Checks exact integer orbit masses of Sigma_{7,5}, structural dimensions of all
five GL(2,5) stabilizer irrep tables, basis789_ids.txt, and integrity/sum stats
of the FP64 numerical pseudo-moment vector w_q00_all.bin.
Also runs 5 adversarial tamper negative tests to confirm the verifier rejects
corrupted orbit tables, broken irrep sums, and tampered pseudo-moments.
"""
from __future__ import annotations

import pathlib
import struct
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "data"


def om_order(m: int, q: int = 5) -> int:
    res = 2 * (q ** (m * (m - 1))) * (q**m + 1)
    for i in range(1, m):
        res *= q ** (2 * i) - 1
    return res


def expected_sigma75_masses() -> dict[int, int]:
    q = 5
    iso1 = (q**3 + 1) * (q**2 - 1) // (q - 1)
    iso1_4 = (q**2 + 1) * (q - 1) // (q - 1)
    iso2 = iso1 * iso1_4 // (q + 1)
    return {
        0: om_order(3, q),
        1: iso1 * iso1 * om_order(2, q),
        2: iso2 * iso2 * om_order(1, q),
    }


def check_orbits(lines: list[str]) -> dict[str, int]:
    n_decl = int(lines[0].strip())
    body = lines[1:]
    if len(body) != n_decl:
        raise ValueError(f"orbit count mismatch: declared {n_decl}, got {len(body)}")
    k_cnt = {0: 0, 1: 0, 2: 0}
    k_mass = {0: 0, 1: 0, 2: 0}
    for idx, ln in enumerate(body):
        parts = ln.split()
        if len(parts) < 17:
            raise ValueError(f"short orbit row {idx}")
        k = int(parts[0])
        mass = int(parts[1])
        if k not in k_cnt or mass <= 0:
            raise ValueError(f"invalid (k={k}, mass={mass}) at row {idx}")
        k_cnt[k] += 1
        k_mass[k] += mass
    exp = expected_sigma75_masses()
    for k in (0, 1, 2):
        if k_mass[k] != exp[k]:
            raise ValueError(f"mass mismatch layer k={k}: got {k_mass[k]}, expected {exp[k]}")
    total = sum(k_mass.values())
    if total != 76_928_709_312:
        raise ValueError(f"total mass mismatch: {total}")
    if n_decl != 2820:
        raise ValueError(f"unexpected orbit count: {n_decl}")
    return {"orbits": n_decl, "total_mass": total, **k_cnt}


def check_hq_irreps(lines: list[str]) -> tuple[int, list[tuple[int, int, int]]]:
    expected_orders = {0: 480, 1: 40, 2: 40, 3: 8, 4: 12}
    expected_counts = {0: 16, 1: 8, 2: 8, 3: 5, 4: 6}
    pos = 0
    total_irreps = 0
    summary = []
    for exp_cid in range(5):
        cid, nH, nU = map(int, lines[pos].split())
        pos += 1
        if cid != exp_cid or nH != expected_orders[exp_cid] or nU != expected_counts[exp_cid]:
            raise ValueError(f"header mismatch: ({cid}, {nH}, {nU})")
        sum_d2 = 0
        for _ in range(nU):
            _, d_s, mult_s, is_real_s = lines[pos].split()
            pos += 1
            d, mult, is_real = int(d_s), int(mult_s), int(is_real_s)
            if mult not in (1, 2) or is_real not in (0, 1) or d <= 0:
                raise ValueError("invalid irrep metadata")
            sum_d2 += mult * d * d
            # verify row lengths
            exp_vals = d * d if is_real else 2 * d * d
            for _ in range(nH):
                if len(lines[pos].split()) != exp_vals:
                    raise ValueError(f"irrep matrix row length mismatch at line {pos+1}")
                pos += 1
        if sum_d2 != nH:
            raise ValueError(f"sum(mult*d^2)={sum_d2} != |H|={nH} for cid={cid}")
        total_irreps += nU
        summary.append((cid, nH, nU))
    if pos != len(lines):
        raise ValueError(f"trailing lines in hq_irreps.txt: {pos} != {len(lines)}")
    return total_irreps, summary


def check_w_bin(buf: bytes) -> dict[str, float]:
    if len(buf) < 4:
        raise ValueError("truncated header")
    nw = struct.unpack_from("<i", buf, 0)[0]
    if nw != 2820 or len(buf) != 4 + 8 * nw:
        raise ValueError(f"bad w_q00_all.bin layout: nw={nw}, bytes={len(buf)}")
    ws = struct.unpack_from(f"<{nw}d", buf, 4)
    if any(w != w or abs(w) > 1e6 for w in ws):
        raise ValueError("NaN or unbounded entry in w_q00_all.bin")
    sw = sum(ws)
    if abs(sw - 1.0) > 1e-10:
        raise ValueError(f"normalization failed: sum(w) = {sw}")
    return {"nw": nw, "sum": sw, "min": min(ws), "max": max(ws), "w894": ws[894]}


def check_basis_ids(tokens: list[str]) -> int:
    n = int(tokens[0])
    ids = [int(t) for t in tokens[1:]]
    if n != 789 or len(ids) != n or len(set(ids)) != n:
        raise ValueError(f"basis789 mismatch: n={n}, len={len(ids)}, uniq={len(set(ids))}")
    if ids[0] != 894 or any(i < 0 or i >= 2820 for i in ids):
        raise ValueError("basis789 invalid id or missing identity orbit 894")
    return n


def run_tamper_tests(
    orb_lines: list[str],
    ir_lines: list[str],
    w_buf: bytes,
    b_tokens: list[str],
) -> None:
    def must_fail(name: str, fn) -> None:
        try:
            fn()
        except ValueError:
            print(f"[TAMPER-REJECT PASS] {name}")
            return
        raise AssertionError(f"tamper test failed to reject: {name}")

    # 1. Perturb mass of first orbit by +1
    bad_orb = orb_lines[:]
    p = bad_orb[1].split()
    p[1] = str(int(p[1]) + 1)
    bad_orb[1] = " ".join(p)
    must_fail("orbit mass +1", lambda: check_orbits(bad_orb))

    # 2. Break sum(mult*d^2) = |H| in hq_irreps header
    bad_ir = ir_lines[:]
    bad_ir[0] = "0 481 16"
    must_fail("irrep group order tampered", lambda: check_hq_irreps(bad_ir))

    # 3. Shift w[894] by +1e-6 (breaks a.w == 1)
    ws = list(struct.unpack_from("<2820d", w_buf, 4))
    ws[894] += 1e-6
    bad_w = struct.pack("<i", 2820) + struct.pack("<2820d", *ws)
    must_fail("w_q00_all.bin normalization shift", lambda: check_w_bin(bad_w))

    # 4. Zero out w vector
    zero_w = struct.pack("<i", 2820) + struct.pack("<2820d", *([0.0] * 2820))
    must_fail("w_q00_all.bin all-zero", lambda: check_w_bin(zero_w))

    # 5. Duplicate basis ID in basis789_ids.txt
    bad_b = b_tokens[:]
    bad_b[2] = bad_b[1]
    must_fail("basis789 duplicate ID", lambda: check_basis_ids(bad_b))


def main() -> None:
    orb_lines = (DATA / "sigma75_orbits.txt").read_text().splitlines()
    ir_lines = (DATA / "hq_irreps.txt").read_text().splitlines()
    w_buf = (DATA / "w_q00_all.bin").read_bytes()
    b_tokens = (DATA / "basis789_ids.txt").read_text().split()

    orb = check_orbits(orb_lines)
    n_irr, irr_sum = check_hq_irreps(ir_lines)
    wst = check_w_bin(w_buf)
    nb = check_basis_ids(b_tokens)

    print(f"[PASS] sigma75_orbits.txt: orbits={orb['orbits']} (k2={orb[2]}, k1={orb[1]}, k0={orb[0]}), total_mass={orb['total_mass']:,}, diff=0")
    print(f"[PASS] hq_irreps.txt: total_unique_irreps={n_irr}, groups={irr_sum}")
    print(f"[PASS] basis789_ids.txt: count={nb}, id_orb=894 present, all unique in [0,2819]")
    print(f"[PASS] w_q00_all.bin (FP64 numerical vector): nw={wst['nw']}, sum(w)={wst['sum']:.12f}, range=[{wst['min']:.6f}, {wst['max']:.6f}], w[894]={wst['w894']:.6f}")
    print("[NOTE] This script verifies bundled metadata and exact integer orbit/irrep counts ONLY.")
    print("[NOTE] Full 115-block FP64 Cholesky requires the 2.6 GB sigma75_E.bin (not bundled).")

    run_tamper_tests(orb_lines, ir_lines, w_buf, b_tokens)
    print("LOCAL PAPER04 ARTIFACT & TAMPER CHECKS: ALL PASSED")


if __name__ == "__main__":
    main()
