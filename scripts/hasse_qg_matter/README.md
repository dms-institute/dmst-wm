# Hasse Resolvent Quantum Gravity & Matter Benchmark

Reproducibility scripts, Lean 4 formal proofs, and compiled C++ MC kernels for [`papers/hasse-resolvent-qg-matter.md`](../../papers/hasse-resolvent-qg-matter.md): *Quantum Gravity and Matter Fields from the RCD Hasse Resolvent*.

## Usage

```bash
# 1. Fast Python smoke test (~5s, smaller N and fewer seeds)
python3 scripts/hasse_qg_matter/hasse_qg_benchmark.py --quick

# 2. Full Python benchmark
python3 scripts/hasse_qg_matter/hasse_qg_benchmark.py

# 3. 3+1D spin-2 graviton dispersion, helicity-2 isotropy & universal G_ind (GHY 1/2)
python3 scripts/hasse_qg_matter/graviton_spin2_test.py --quick   # fast (~6s)
python3 scripts/hasse_qg_matter/graviton_spin2_test.py           # full paper params

# 4. Real DESI DR2 Table IV BAO + Planck 2018 CMB confrontation & soft-SUSY resolution
python3 scripts/hasse_qg_matter/everpresent_lambda_desi.py
python3 scripts/hasse_qg_matter/chiral_bf_cancellation.py
python3 scripts/hasse_qg_matter/soft_susy_alpha_ep.py

# 5. Verify Lean 4 zero-axiom proofs (Theorems 1, 2, & local non-Abelian gauge covariance)
lean scripts/hasse_qg_matter/HasseResolventTheorems.lean

# 6. Exact detailed-balance Surya-Henson single-link Hasse MC & PT / interior 2-pt correlators
g++ -O3 -march=native -fopenmp scripts/hasse_qg_matter/hasse_mc_detailed_balance.cpp -llapack -lblas -o /tmp/hasse_mc_db
/tmp/hasse_mc_db 240 3000 800.0 1
g++ -O3 -march=native -fopenmp scripts/hasse_qg_matter/hasse_pt_correlators.cpp -llapack -lblas -o /tmp/hasse_pt_corr
/tmp/hasse_pt_corr all
```

All Python scripts require only `numpy` (`hasse_qg_benchmark.py` also imports causal-set generators from `scripts/rcd_v0_2/`). Lean proofs require only Lean 4 core (no Mathlib dependency, zero axioms).
