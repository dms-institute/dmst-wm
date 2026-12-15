# DMST World Model (`dmst-wm`)

Math and physics world models for Dynamical Motif Systems Theory (DMST) and Relational Causal Density (RCD), part of the [Dynamical Motif Systems Institute](https://dmsinstitute.org).

## Contents

- **`DMST_WM/`** — Science and mathematics world model in WMFS format (definitions, observations, and hypotheses).
- **`Physics_WM/`** — World model tracking the RCD action and discrete gravity/matter derivations.
- **`papers/hasse-resolvent-qg-matter.md`** — Application of the `RCD v0.2` Hasse resolvent to Quantum Gravity and Matter: 3+1D Bekenstein–Hawking horizon area law, Sakharov/Jacobson induced gravity, localized Newtonian backreaction, Spin-1 $U(1)$ emergent Maxwell action, Spin-1/2 Dirac fermions & CAR vacuum, and scale-stable 3+1D spectral selection ([`scripts/hasse_qg_matter/`](scripts/hasse_qg_matter/README.md)).
- **`papers/rcd-v0.2.md`** — Directed causal-set definition of `RCD v0.2`: manifold selection, Einstein–Hilbert ($-\alpha R$) and vacuum Weyl ($+\beta C^2$) curvature signatures, Gibbons–Solodukhin analytical derivation, and smeared 4D Benincasa–Dowker benchmarks ([`scripts/rcd_v0_2/`](scripts/rcd_v0_2/README.md)).
- **`papers/rcd-v0.1.md`** — Spacetime definition and empirical testbench for Relational Causal Density (`RCD v0.1`), with reproducible benchmarks in [`scripts/rcd_v0_1/`](scripts/rcd_v0_1/README.md).
- **`RCD_SPEC.md`** — Working specification and derivation notes for Relational Causal Density.
- **`DERIVATION_TARGETS.md`** — Target derivations and falsification criteria.
- **`scripts/`**, **`sim/`** — Numerical simulations and verification scripts for RCD models (`rcd_v3`, `rcd_v4`, etc.).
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
