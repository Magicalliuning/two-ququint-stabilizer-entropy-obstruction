# The two-direction obstruction for flat two-ququint states

The checked theorem [Q5.twoDirections](src/TwoDirections.lean) establishes a lower bound of three on the complex rank of the horizontal concatenation of the two centered step tables. It quantifies over flat unit states, nonzero modulation directions, every compatible frame and nonzero step, with exactly two nonzero complex projective column directions in each table.

This is the branch described in [the technical note](https://github.com/Magicalliuning/two-ququint-stabilizer-entropy-obstruction/blob/d3b88c759ae5e0836074d47691e456eb68808bb9/paper/TWO_DIRECTIONS.md) and previously reported as [partial progress on E28](https://github.com/jpbruneton/open_quantum_problems/issues/230). The proof uses all columns of the second table. It does not settle the general existence of a flat state, a single-table rank bound or the full entropy problem.

The 26 modules include the coordinate and frame identifications connecting the formal matrices to the original question. Read the exact signature and source hashes in [the manifest](manifest.json) and follow [the verification instructions](VERIFY.md).

OpenAI Codex assisted with the proof, formalization, tests and documentation. The internal statement review was performed in a separate Codex session. No claim of human peer review, priority or platform acceptance is made.

