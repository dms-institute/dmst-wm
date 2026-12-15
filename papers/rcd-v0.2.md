# Relational Causal Density v0.2 (`RCD v0.2`) — Document Index

To keep the **domain-agnostic mathematical definition** strictly separate from **domain-specific physics results**, `RCD v0.2` is split into two documents:

1. **Core Definition (DMST, domain-agnostic):** [`papers/rcd-v0.2-definition.md`](rcd-v0.2-definition.md)  
   Formal definition of `RCD v0.2` and `Bal` on directed acyclic causal graphs, structural properties (`1+0D` and `KR-3` vanishing, nilpotency finiteness at $z = 1$), and reference implementation (`eval_rcd_v02`).
2. **Causal-Set Gravity & Curvature Benchmarks (Physics application):** [`papers/rcd-v0.2-causal-set-gravity.md`](rcd-v0.2-causal-set-gravity.md)  
   FLRW Ricci ($-\alpha R$) and vacuum Weyl ($+\beta C^2$) signatures, Gibbons–Solodukhin Jacobi analytic derivation (`69.6%` zero-parameter match), large-$N$ ($N = 360 \to 1000$) head-to-head benchmarks against smeared/unsmeared 4D Benincasa–Dowker, `depth ≤ 3` locality decomposition, and `β = 0` vs `β = 20` KR-3 Monte Carlo controls.
3. **Exploratory Finite-$N$ QFT/Matter Working Note (separate):** [`papers/hasse-resolvent-qg-matter.md`](hasse-resolvent-qg-matter.md)  
   Exploratory finite-$N$ causal-set QFT/gauge/fermion extensions using the Hasse resolvent.
