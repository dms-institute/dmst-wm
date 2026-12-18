# DMST World Model (`dmst-wm`)

Math and physics world models for Dynamical Motif Systems Theory (DMST) and Relational Causal Density (RCD), part of the [Dynamical Motif Systems Institute](https://dmsinstitute.org).

New contributors: see [START_HERE.md](START_HERE.md).

## Papers & Specifications (Separated by Layer)

1. **[`papers/rcd-v0.2-definition.md`](papers/rcd-v0.2-definition.md)** — **Core DMST Definition (domain-agnostic):** Formal definition of Relational Causal Density (`RCD v0.2`) and `Bal` on directed acyclic causal graphs, structural properties (`1+0D` and `KR-3` vanishing, nilpotency finiteness at $z = 1$), and reference implementation.
2. **[`papers/iterated-dynamics-spaces.md`](papers/iterated-dynamics-spaces.md)** — **Core DMST Formalization + Quantum-$D^1$ & Positive-Geometry Applications:** Formal definitions and **27 Lean 4 machine-checked theorems** ([`IteratedDynamicsSpace.lean`](scripts/iterated_dynamics/IteratedDynamicsSpace.lean), 13 core; [`D1QuantumPatterns.lean`](scripts/iterated_dynamics/D1QuantumPatterns.lean), 6 quantum-$D^1$; [`PositiveGeometryQuotient.lean`](scripts/iterated_dynamics/PositiveGeometryQuotient.lean), 8 Positive Geometry / Amplituhedron quotient theorems; all zero `sorry`, zero custom axioms) covering $D^0/D^1/D^2$ path categories, rewrite metrics, bisimilar motif promotion, quantum $D^1$ Plücker-minor entanglement & CHSH ceiling (`|S| ≤ 2`), and the exact 4-phase & if-and-only-if positivity-preservation theorem linking fake $D^1$ paths to Postnikov $\mathrm{Gr}_{\ge 0}(k,n)$ and the tree Amplituhedron $\mathcal{A}_{n,2,2}$ (including a non-planar $K_{3,3}$ universally totally positive quotient corollary; [`scripts/iterated_dynamics/`](scripts/iterated_dynamics/README.md)).
3. **[`papers/rcd-v0.2-causal-set-gravity.md`](papers/rcd-v0.2-causal-set-gravity.md)** *(Primary Physics Preprint Draft)* — **Causal-Set Gravity & Curvature Benchmarks:** FLRW Ricci ($-\alpha R$) and vacuum Weyl ($+\beta C^2$) signatures, zero-parameter Gibbons–Solodukhin Jacobi derivation (`69.6%`), large-$N$ ($N = 360 \to 1000$) benchmarks vs. smeared/unsmeared 4D Benincasa–Dowker (`SNR = 5.72` vs. `0.19–2.57` at $N = 1000$), `depth ≤ 3` locality decomposition (`92.6–99.0%` local), and `β = 0` vs. `β = 20` KR-3 Monte Carlo controls ([`scripts/rcd_v0_2/`](scripts/rcd_v0_2/README.md); index pointer at [`papers/rcd-v0.2.md`](papers/rcd-v0.2.md)).
4. **[`papers/hasse-resolvent-qg-matter.md`](papers/hasse-resolvent-qg-matter.md)** *(Exploratory Finite-$N$ Working Note, separate from `rcd-v0.2`)* — **Gauge & Fermion Extensions on the Hasse Resolvent** ([`scripts/hasse_qg_matter/`](scripts/hasse_qg_matter/README.md)):
   - **Reused foundations (existing Causal Set QFT, reproduced in 3+1D):** Johnston (2009) scalar Hasse retarded propagator $G_R$, Sorkin–Johnston (SJ) scalar vacuum $W_{\text{SJ}}$, horizon area scaling, and Sorkin $V_4^{-1/2}$ scaling.
   - **Novel contributions (finite-$N$):** $U(1)$ and non-Abelian $SU(2)$ link-holonomy Hasse resolvents (exact local gauge invariance & non-commuting $\alpha^4$ Yang–Mills response), 3+1D 4-component Dirac CAR vacua coupled to $SU(2)$ holonomies with exact chiral symmetry, **zero-axiom Lean 4 proofs** of finite-$N$ resolvent variation and discrete non-Abelian Noether current conservation ([`HasseResolventTheorems.lean`](scripts/hasse_qg_matter/HasseResolventTheorems.lean)), and the Parallel Tempering discovery that `RCD v0.2` seals the sparse-$h=3$ loophole in `SJ + BD`.
   - **Open / heuristic:** Full $\rho \to \infty$ continuum limit of curved non-Abelian gauge-coupled 3+1D Hasse resolvents (§5.3); no observational cosmology/DESI claims are made.
5. **[`papers/rcd-v0.1.md`](papers/rcd-v0.1.md)** — Earlier undirected `RCD v0.1` definition and benchmarks ([`scripts/rcd_v0_1/`](scripts/rcd_v0_1/README.md)).

## Contents

- **`lean_goals/`** — Machine-checked **Lean 4 Verification Goals** (14 open zero-Mathlib targets across **Physics** [`RCD v0.2`, causal sets, discrete gauge/QFT] and **Math** [Differential Geometry × Positive Geometry × Dynamical Systems]), verified by `python3 lean_goals/check_goals.py` ([`lean_goals/README.md`](lean_goals/README.md)).
- **`DMST_WM/`** — Science and mathematics world model in WMFS format (definitions, observations, and hypotheses).
- **`Consciousness_WM/`**: the Consciousness Phenomena Benchmark (CPB v0.3) as a hypothesis space. It has 100 constraint definitions and Lean-checked lemmas that rule out whole model classes ([`scripts/consciousness/`](scripts/consciousness/README.md)).
- **`Physics_WM/`** — World model tracking the RCD action and discrete gravity/matter derivations.
- **`RCD_SPEC.md`** — Working specification and derivation notes for Relational Causal Density.
- **`DERIVATION_TARGETS.md`** — Target derivations and falsification criteria.
- **`scripts/`**, **`sim/`** — Numerical simulations and verification scripts for RCD models (`rcd_v0_2`, `hasse_qg_matter`, `rcd_v3`, `rcd_v4`, etc.).
- **`creative_ai/`** — Supporting experiments and scripts.
- **`tools/general_knowledge/`** — Helper scripts for building math, physics, and computer-science Wikipedia-cited WMFS records.

## Checking the world models

Use the reference WMFS checker from [`world-model`](https://github.com/dms-institute/world-model):

```bash
python3 /path/to/world-model/tools/wmfs.py check DMST_WM
python3 /path/to/world-model/tools/wmfs.py check Physics_WM
```

## Status

Work in progress. Claims in `DMST_WM/` and `Physics_WM/` carry explicit provenance and derivation status; unchecked hypotheses are reported as such by `wmfs.py check`.

Private source links are omitted from the public records.

## License

Code (`scripts/`, `sim/`, `tools/`, `creative_ai/`) is licensed under Apache-2.0 (`LICENSE`). World-model records and writing (`DMST_WM/`, `Physics_WM/`, `*.md`) are licensed under CC-BY-4.0 ([LICENSE-DATA.md](LICENSE-DATA.md)).
