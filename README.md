# A Rank-Two Row-Product Obstruction and a Degree-14 Sum-of-Squares Barrier for Flat Two-Ququint Rays

Author: **Liuning Peng** ([ORCID 0009-0004-2819-1782](https://orcid.org/0009-0004-2819-1782))

## Summary

We study the conjectured two-ququint ($d = 5$) maximum stabilizer purity lower bound $P(z) = 25^{-1}\sum_{a \in \mathbb{F}_5^4} |z^\dagger D_a z|^4 \ge 49/625$, which **remains open**. This paper establishes two independent structural obstructions, strictly separating rigorous interval-arithmetic theorems from floating-point numerical evidence:

1. **Rigorous Theorem 1 (50-digit outward interval arithmetic)**: Rules out rank-one row-product realizations on the four-row support ($\operatorname{rank}_{\mathbb{C}} G_d \ge 2$).
2. **Numerical Barrier (FP64, not a formal proof)**: Degree-14 $\Sigma_{7,5}$ sum-of-squares relaxation (`76,928,709,312` relations, `2,820` orbits, `115/115` blocks) stays stalled at the flat-ray purity `1/13`.

## Contents

- `paper/main.pdf`, `paper/main.tex` — Manuscript
- `scripts/` — `round60_rigorous.py` and `verify_paper04_local.py`
- `data/` — Orbit/irrep index tables and `w_q00_all.bin`

## AI-Assistance Disclosure

AI assistants contributed to script implementation, literature checks, and manuscript editing/review. No AI system is credited as an author.

## License

MIT License — see `LICENSE`.

## 2026-12-27 Update: Extended Clifford Stabilizer & 5-adic Obstructions (`stabilizer_and_5adic_20261227/`)

The general unconstrained conjecture ($P \ge 49/625$ for all normalized $\psi \in \mathbb{C}^{25}$) remains **OPEN** (free orbits and part of the order-2 stabilizer branch remain unresolved; no full-problem Lean 4 proof).

Verified partial theorems added (excluding large tarballs; staged `5adic/residue11.py` line-27 `assert` replaced with explicit `ValueError` so `python3 -O` cannot skip the check):
- **Nontrivial extended Clifford stabilizer (order $> 1$):** $P > 76950999/10^9 > 1/13$, ruling out all completely flat states ($|\chi_{u,v}|^2 = 1/26$ for all non-origin $(u,v)$).
- **Stabilizer order $\ge 3$:** $P \ge 49/625$, with equality precisely on two cubic-phase orbits ($117{,}000{,}000$ rays).
- **5-adic local analysis (`5adic/`):** rank-15 exclusions restricted to ramification $e = v(\omega - 1) \in \{3, 5, 7\}$.

**Mandatory Prior-Art Attribution:** T. Correia (`doi:10.5281/zenodo.25349492`, 2026-12-17), `aiXiv:2612.03144`, Knipfer et al. (`arXiv:2607.07197`), upstream OMA support-size PRs `#373953`–`#384444` (disjoint from our stabilizer-order theorems), and the author's earlier public gists on parity/antiunitary/flat-endpoint bounds.

See the [symmetry results](stabilizer_and_5adic_20261227/relay/RESULTS.md) and [5-adic report](stabilizer_and_5adic_20261227/5adic/RESULT.md) for hypotheses and exclusions. The scripts still use assertions elsewhere. Run them with assertions enabled. Some data and execution logs referenced in the reports are outside this snapshot.

Check the files distributed in this update with `(cd stabilizer_and_5adic_20261227 && shasum -a 256 -c SHA256SUMS.txt)`.
