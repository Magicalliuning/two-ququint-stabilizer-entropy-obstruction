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
