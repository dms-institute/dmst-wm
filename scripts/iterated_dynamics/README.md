# Iterated Dynamics Spaces (`D^0, D^1, D^2, ..., D^n`)

Lean 4 formalization and Python verification suite for [`papers/iterated-dynamics-spaces.md`](../../papers/iterated-dynamics-spaces.md).

## Usage

```bash
# Machine-check all 13 core theorems + 6 quantum-D^1 theorems in pure Lean 4 core (~2s each, zero sorry, zero custom axioms)
lean scripts/iterated_dynamics/IteratedDynamicsSpace.lean
lean scripts/iterated_dynamics/D1QuantumPatterns.lean

# Run core finite verification suite (D^1 diamond rewrite metric, holonomy flatness,
# coarsest bisimulation vs lossy phantom shortcuts, and D^0 -> M_1 -> M_2 tower)
python3 scripts/iterated_dynamics/iterated_dynamics_demo.py

# Run quantum-D^1 application checks (causal-set bipartition & common-past V-fork SJ entanglement,
# exact Lagrange-Plucker purity identity, and positive-weight CHSH <= 2 vs U(1)-phased D^1 2*sqrt(2))
python3 scripts/iterated_dynamics/d1_quantum_patterns_demo.py
```
