# RCD v0.2 Causal-Set Benchmarks

Reproducible code accompanying [`papers/rcd-v0.2.md`](../../papers/rcd-v0.2.md).

```bash
# Fast smoke check (~5s, N=160, 4 seeds)
python3 scripts/rcd_v0_2/rcd_v02_benchmark.py --quick

# Full paper settings (N=360, 12 seeds)
python3 scripts/rcd_v0_2/rcd_v02_benchmark.py
```

Requires only Python 3.10+ and NumPy.
