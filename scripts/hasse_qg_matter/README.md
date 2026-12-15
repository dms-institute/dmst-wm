# Hasse Resolvent Quantum Gravity & Matter Benchmark

Reproducibility scripts, Lean 4 formal proofs, and compiled C++ MC kernels for [`papers/hasse-resolvent-qg-matter.md`](../../papers/hasse-resolvent-qg-matter.md): *Quantum Gravity and Matter Fields from the RCD Hasse Resolvent*.

## Usage

```bash
# 1. Fast Python smoke test (~5s, smaller N and fewer seeds)
python3 scripts/hasse_qg_matter/hasse_qg_benchmark.py --quick

# 2. Full Python benchmark
python3 scripts/hasse_qg_matter/hasse_qg_benchmark.py

# 3. Verify Lean 4 zero-axiom proofs (Theorems 1, 2, & local non-Abelian gauge covariance)
lean scripts/hasse_qg_matter/HasseResolventTheorems.lean

# 4. Compile & run C++ LAPACK large-N (N = 300..450) A_31D scale check and connected Hasse MC
g++ -O3 -march=native -fopenmp scripts/hasse_qg_matter/hasse_mc_fast.cpp -llapack -lblas -o /tmp/hasse_mc_fast
/tmp/hasse_mc_fast 300 600 150.0
```

Python benchmark requires only `numpy` (imports causal-set generators from `scripts/rcd_v0_2/`). Lean proofs require only Lean 4 core (no Mathlib dependency, zero axioms).
