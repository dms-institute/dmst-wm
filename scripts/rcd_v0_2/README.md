# RCD v0.2 Causal-Set Benchmarks

Reproducible code accompanying [`papers/rcd-v0.2.md`](../../papers/rcd-v0.2.md). Requires only Python 3.10+ and NumPy.

## Quick Start

```bash
# Fast smoke check (~5s, N=160, 4 seeds)
python3 scripts/rcd_v0_2/rcd_v02_benchmark.py --quick

# Full summary benchmark (N=360, 12 seeds)
python3 scripts/rcd_v0_2/rcd_v02_benchmark.py
```

## Full Paper Reproduction Scripts

| Script | Paper Section |
|---|---|
| `rcd_causal_sets.py` | Core directed causal-set resolvent, Minkowski sprinklings, KR-3, ER-DAG |
| `rcd_v02_scaling.py`, `rcd_v02_multiseed.py` | §3: Multi-seed scaling ($N = 128 \to 512$) across `1+0D`, `1+1D`–`4+1D`, `KR-3`, `ER` |
| `rcd_v02_dim_selection.py` | §3: Resource-normalized $\text{RCD} = \text{RC}_{\text{ent}}/(N+E)$ and $\text{Bal}$ |
| `rcd_v02_exact_ppwave.py` | §4.1: Exact-geodesic 3+1D vacuum pp-wave Weyl response (20 paired seeds) |
| `rcd_v02_torus_bulk_shear.py` | §4.1: Boundary-free $\mathbb{T}^3$ Bianchi I shear (`30/30` negative, $-\varepsilon^{1.905}$) |
| `rcd_v02_ricci_vs_weyl_torus.py` | §4.1: 3-way $\mathbb{T}^3$ separation (FLRW vs. exact vacuum Kasner) |
| `rcd_v02_ricci_sign_test.py` | §4.2: Volume-matched `cosh` ($R>0$) vs. `cos` ($R<0$) Ricci-sign falsification |
| `rcd_v02_analytic_integral.py` | §5: Exact Jacobi operator-trace + Gibbons–Solodukhin 69.6% Ricci slope match |
| `rcd_v02_full_physics_battery.py` | §4.2, §6: Locality $z$-sweep, localized Gaussian bump, and 4D BD comparison |
