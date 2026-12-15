"""Testing Intrinsic Dimension-Selection Tradeoffs on RCD v0.2 (N = 512, 3 seeds).

Compares 1+1D, 2+1D, 3+1D, 4+1D Minkowski causal sets vs. KR-3 and ER(0.15) on:
  1. True RCD density:            RC_ent / (N + E)
  2. Degree-compensated density:  RC_ent * sqrt(<k>) / (N + E)
  3. Deep-diamond branching <H>:  mean H_spatial over indirect pairs with depth >= 3
  4. Balanced density x richness: (RC_ent / (N + E)) * <H>_{depth >= 3}
  5. Discrete curvature proxy:    fraction of intervals with 0, 1, 2 intermediate elements
                                  (Alexandrov interval abundance N_0, N_1, N_2)
"""

from __future__ import annotations

import math
import numpy as np

from rcd_causal_sets import (
    build_er_dag,
    build_kr_poset,
    minkowski_sprinkling,
    normalized_dag_adj,
    transitive_closure,
)


def eval_dim_tradeoff(L: np.ndarray, z: float = 1.0) -> dict[str, float]:
    n = L.shape[0]
    e = float(L.sum())
    mean_k = max(e / n, 1.0)
    I = np.eye(n)
    C = transitive_closure(L)
    A = normalized_dag_adj(L, mode="sym")
    G = np.linalg.solve(I - z * A, I)
    K = G - I - z * A
    K[L > 0.5] = 0.0
    np.fill_diagonal(K, 0.0)

    depth = np.full((n, n), -1, dtype=np.int16)
    L_bool = L > 0.5
    for i in range(n - 1, -1, -1):
        depth[i, i] = 0
        nbrs = np.flatnonzero(L_bool[i])
        if len(nbrs) > 0:
            sub = depth[nbrs]
            best = np.max(np.where(sub >= 0, sub + 1, -1), axis=0)
            depth[i] = np.maximum(depth[i], best)

    G_strict = G - I
    K_ent = np.zeros_like(K)
    deep_H_vals: list[float] = []

    for i in range(n):
        js = np.flatnonzero((L[i] < 0.5) & (depth[i] >= 2))
        if len(js) == 0:
            continue
        vs = np.flatnonzero(G_strict[i] > 1e-15)
        if len(vs) == 0:
            continue
        F = G_strict[i, vs][:, None] * G_strict[np.ix_(vs, js)]
        tot = F.sum(axis=0)
        valid = tot > 1e-15
        if not np.any(valid):
            continue
        jv = js[valid]
        Fv = F[:, valid] / tot[valid][None, :]
        with np.errstate(divide="ignore", invalid="ignore"):
            H_int = -np.sum(
                np.where(Fv > 1e-15, Fv * np.log2(np.where(Fv > 1e-15, Fv, 1.0)), 0.0),
                axis=0,
            )
        d_vec = np.maximum(1.0, depth[i, jv].astype(np.float64) - 1.0)
        H_spatial = np.maximum(0.0, H_int - np.log2(d_vec))
        K_ent[i, jv] = K[i, jv] * H_spatial
        deep_mask = depth[i, jv] >= 3
        if np.any(deep_mask):
            deep_H_vals.extend(H_spatial[deep_mask].tolist())

    ev = np.maximum(np.linalg.eigvalsh(K_ent.T @ K_ent), 0.0)
    rc_ent = float(np.sum(np.log2(1.0 + ev)))
    ev_deg = np.maximum(np.linalg.eigvalsh((K_ent * math.sqrt(mean_k)).T @ (K_ent * math.sqrt(mean_k))), 0.0)
    rc_ent_deg = float(np.sum(np.log2(1.0 + ev_deg)))

    denom = n + e
    rcd_ent = rc_ent / denom
    rcd_deg = rc_ent_deg / denom
    mean_H_deep = float(np.mean(deep_H_vals)) if deep_H_vals else 0.0
    rcd_bal = rcd_ent * mean_H_deep
    rcd_bal_deg = rcd_deg * mean_H_deep

    return {
        "mean_k": mean_k,
        "rcd_ent": rcd_ent * 1000.0,       # x 1e3 for readability
        "rcd_deg": rcd_deg * 1000.0,       # x 1e3
        "mean_H_deep": mean_H_deep,
        "rcd_bal": rcd_bal * 1000.0,       # x 1e3
        "rcd_bal_deg": rcd_bal_deg * 1000.0,
    }


def main() -> None:
    N = 512
    seeds = (1, 2, 3)
    geoms = [
        ("1+1D", lambda s: minkowski_sprinkling(N, 2, seed=s)),
        ("2+1D", lambda s: minkowski_sprinkling(N, 3, seed=s)),
        ("3+1D", lambda s: minkowski_sprinkling(N, 4, seed=s)),
        ("4+1D", lambda s: minkowski_sprinkling(N, 5, seed=s)),
        ("KR-3", lambda s: build_kr_poset(N, seed=s)),
        ("ER(0.15)", lambda s: build_er_dag(N, p=0.15, seed=s)),
    ]
    print(f"=== INTRINSIC DIMENSION TRADEOFFS (N = {N}, {len(seeds)} seeds, z = 1.0) ===")
    print(
        f"  {'Geom':<9} | {'<k>':>5} | {'RCD*1e3':>8} | {'RCD√k*1e3':>9} | "
        f"{'<H_deep>':>8} | {'Bal*1e3':>8} | {'Bal√k*1e3':>9}"
    )
    print("  " + "-" * 74)
    for name, fn in geoms:
        ms = [eval_dim_tradeoff(fn(s), z=1.0) for s in seeds]
        avg = {k: float(np.mean([m[k] for m in ms])) for k in ms[0]}
        print(
            f"  {name:<9} | {avg['mean_k']:>5.2f} | {avg['rcd_ent']:>8.3f} | "
            f"{avg['rcd_deg']:>9.3f} | {avg['mean_H_deep']:>8.3f} | "
            f"{avg['rcd_bal']:>8.3f} | {avg['rcd_bal_deg']:>9.3f}"
        )


if __name__ == "__main__":
    main()
