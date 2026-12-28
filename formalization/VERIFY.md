# Reproducing the proofs

The target is Lean 4.33.1 (commit `819816b2e0a3bf405af45ae5c7af2491d8f5bee6`) with [Mathlib at 0df444a](https://github.com/leanprover-community/mathlib4/tree/0df444a360eaa60ab8c11dca51a86af692955474). Use Python 3.9 or later. The verification script does not download or install packages.

Start with a clean, trusted, compiled checkout of that Mathlib revision and its pinned dependencies. For example, with elan and Git installed:

```sh
git clone https://github.com/leanprover-community/mathlib4.git mathlib4
git -C mathlib4 checkout --detach 0df444a360eaa60ab8c11dca51a86af692955474
(cd mathlib4 && lake exe cache get)
```

From the directory containing this file, use:

```sh
python3 verify.py --check-only
python3 verify.py --mathlib /absolute/path/to/mathlib4
```

The first command checks source bytes only. The second compiles the sources in manifest order with Lean, then queries each declaration and its transitive axioms. Use `--only ID` for one entry in `manifest.json`. Run groups separately because module names can overlap. The script uses new build directories and reads only the designated compiled libraries and the current group's build products through its Lean search path.

The manifest lists source digests, checked signatures and expected axiom sets. The accepted source packages were independently replayed from clean project output directories against prebuilt dependencies. The allowed axioms were `propext`, `Classical.choice` and `Quot.sound`. A separate Codex session compared the definitions, hypotheses, quantifiers and scope of each theorem with its intended statement. Replaying a theorem does not establish priority or peer review.

