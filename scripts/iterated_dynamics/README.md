# Iterated Dynamics Spaces (`D^0, D^1, D^2, ..., D^n`)

Lean 4 formalization and Python verification suite for [`papers/iterated-dynamics-spaces.md`](../../papers/iterated-dynamics-spaces.md).

## Usage

```bash
# Machine-check all 13 theorems in pure Lean 4 core (~2s, zero sorry, zero custom axioms)
lean scripts/iterated_dynamics/IteratedDynamicsSpace.lean

# Run finite verification suite (D^1 diamond rewrite metric, holonomy flatness,
# coarsest bisimulation vs lossy phantom shortcuts, and D^0 -> M_1 -> M_2 tower)
python3 scripts/iterated_dynamics/iterated_dynamics_demo.py
```
