# Hasse Resolvent Quantum Gravity & Matter Benchmark

Reproducibility scripts for [`papers/hasse-resolvent-qg-matter.md`](../../papers/hasse-resolvent-qg-matter.md): *Quantum Gravity and Matter Fields from the RCD Hasse Resolvent: Horizon Area Law, Induced Gravity, Emergent Maxwell/Dirac Fields, and Spectral 3+1D Selection*.

## Usage

```bash
# Fast smoke test (~5s, smaller N and fewer seeds)
python3 scripts/hasse_qg_matter/hasse_qg_benchmark.py --quick

# Full paper parameters
python3 scripts/hasse_qg_matter/hasse_qg_benchmark.py
```

Requires only `numpy` (imports causal-set generators from `scripts/rcd_v0_2/`).
