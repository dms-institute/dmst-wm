# Iterated Dynamics Spaces (`D^0, D^1, D^2, ..., D^n`)

Lean 4 formalization and Python verification suite for [`papers/iterated-dynamics-spaces.md`](../../papers/iterated-dynamics-spaces.md).

## Usage

```bash
# Machine-check all 27 theorems in pure Lean 4 core (~2s each, zero sorry, zero custom axioms)
lean scripts/iterated_dynamics/IteratedDynamicsSpace.lean
lean scripts/iterated_dynamics/D1QuantumPatterns.lean
lean scripts/iterated_dynamics/PositiveGeometryQuotient.lean

# Run core finite verification suite (D^1 diamond rewrite metric, holonomy flatness,
# coarsest bisimulation vs lossy phantom shortcuts, and D^0 -> M_1 -> M_2 tower)
python3 scripts/iterated_dynamics/iterated_dynamics_demo.py

# Run quantum-D^1 application checks (causal-set bipartition & common-past V-fork SJ entanglement,
# exact Lagrange-Plucker purity identity, and positive-weight CHSH <= 2 vs U(1)-phased D^1 2*sqrt(2))
python3 scripts/iterated_dynamics/d1_quantum_patterns_demo.py

# Run Positive Geometry / Amplituhedron quotient checks (4-phase classification on A_{5,2,2},
# 261/261 exact IFF theorem stress test across Gr_+(2,5), Gr_+(2,6), Gr_+(3,6),
# non-planar K_{3,3} totally-positive quotient corollary, and honest dRCD negative check)
python3 scripts/iterated_dynamics/positive_geometry_quotient_demo.py
```
