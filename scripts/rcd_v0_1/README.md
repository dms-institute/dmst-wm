# RCD v0.1 Reference Implementation & Benchmarks

Reproducible code accompanying [`papers/rcd-v0.1.md`](../../papers/rcd-v0.1.md).

## Files

- `rcd_core.py` — Reference implementation of `rcd_v01`, non-backtracking walk operators, and regularized observational step-operator estimation.
- `run_benchmarks.py` — Self-contained suite (NumPy only) reproducing all physical, scaling, Option A $\to$ B recursion, observational/confounder, nonlinear `tanh`, 2D Gray–Scott PDE, Conway's Game of Life, and 6-node reflection-positivity benchmarks.
- `run_levin_benchmarks.py` — Evaluates `RCD v0.1` against the three Michael Levin lab datasets (Biswas et al. 2021 BioModels GRNs, Pigozzi et al. 2025 GRN learning tables, and Zhang et al. 2023/2024 `cell_research` sorting trajectories).

## Running

```bash
python3 scripts/rcd_v0_1/run_benchmarks.py
python3 scripts/rcd_v0_1/run_levin_benchmarks.py
```

Pass `--grn-dir`, `--pigozzi-file`, and `--cell-dir` to `run_levin_benchmarks.py` if your local checkouts live in different paths.
