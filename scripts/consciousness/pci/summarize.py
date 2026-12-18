import json, numpy as np
R = [dict(r, seed=s) for s in (0,1) for r in json.load(open(f"pci_vs_synergy_seed{s}.json"))["rows"]]
R = [r for r in R if 0.02 < r["rate"] < 0.9]   # drop saturated/silent (PCI undefined/artifactual there)
print("n non-saturated points:", len(R))
for pk in ("PCI", "PCI_amp2", "LZ_rel"):
  for wk in ("WMS_l1_half_s1","WMS_l1_atomic_s1","WMS_l5_half_s1","WMS_l1_half_s5"):
    pos = np.array([r[pk] for r in R if r[wk] > 0]); neg = np.array([r[pk] for r in R if r[wk] <= 0])
    # best single PCI threshold separating WMS>0 from WMS<=0 (balanced accuracy, either direction)
    best = (0, None)
    for t in np.unique(np.r_[pos, neg]):
      for sgn in (1, -1):
        acc = 0.5*(np.mean(sgn*pos > sgn*t) + (np.mean(sgn*neg <= sgn*t) if len(neg) else 1)); best = max(best, (acc, (round(float(t),3), sgn)))
    print(f"{pk:9s} {wk:18s} WMS>0: n={len(pos)} median={np.median(pos):.3f} IQR=[{np.percentile(pos,25):.3f},{np.percentile(pos,75):.3f}] | WMS<=0: n={len(neg)} median={np.median(neg) if len(neg) else float('nan'):.3f} | best thr={best[1]} balacc={best[0]:.2f}")
