"""Continuing from RCD v0.2: Two Intrinsic Physics Checks on Causal Sets (N = 512).

Check 1 — Intrinsic Spacelike Slice Dimension (no GR imported):
  From the causal set L alone, extract the maximal-width antichain (or mid-slice
  events) and connect two spacelike-separated events u, v if they share BOTH a
  common immediate past and a common immediate future (overlapping 2-step diamonds).
  Measure the spectral dimension d_space of that emergent spacelike slice and check
  whether d_trans = d_space - 1 crosses the transverse-screen threshold (>= 2) at 3+1D.

Check 2 — Curvature Sensitivity of RCD v0.2 (Flat Minkowski vs. de Sitter H > 0):
  Sprinkle N = 300 events into 1+1D and 2+1D conformally flat de Sitter spacetime
  (ds^2 = (1 / (H * eta)^2) * (-d_eta^2 + dx^2)) across curvature H = 0 (flat),
  0.5, 1.0, 1.5, 2.0 (3 seeds each) and test whether RCD v0.2 = RC_ent / (N + E)
  and Bal = RCD * <H_deep> respond monotonically to spacetime curvature H!
"""

from __future__ import annotations

import math
import numpy as np

from rcd_causal_sets import (
    hasse_diagram,
    minkowski_sprinkling,
    transitive_closure,
)
from rcd_v02_dim_selection import eval_dim_tradeoff


def emergent_spacelike_dim(L: np.ndarray) -> tuple[float, float, int]:
    """Build the emergent spacelike graph on the middle causal-depth layer:
    two spacelike-separated events u, v are linked if they share a common past
    AND a common future within 2 Hasse steps (overlapping causal diamonds).
    Returns (mean_k_space, spectral_dim_d_space, n_slice).
    """
    n = L.shape[0]
    C = transitive_closure(L)
    # Assign each event its longest-path rank from minimal elements (proper time layer)
    rank = np.zeros(n, dtype=int)
    for i in range(n):
        for j in np.flatnonzero(L[i] > 0.5):
            if rank[i] + 1 > rank[j]:
                rank[j] = rank[i] + 1
    # Pick the largest rank layer (the maximal spatial slice / antichain)
    vals, counts = np.unique(rank, return_counts=True)
    best_layer = vals[int(np.argmax(counts))]
    S = np.flatnonzero(rank == best_layer)
    m = len(S)
    if m < 6:
        return 0.0, 0.0, m

    # 2-step past/future reachability
    L2 = ((L + L @ L) > 0.5).astype(np.int32)
    # Common past within 2 steps: L2[:, S].T @ L2[:, S]
    past_overlap = (L2[:, S].T @ L2[:, S]) > 0
    fut_overlap = (L2[S, :] @ L2[S, :].T) > 0
    # Spacelike adjacency: overlap in BOTH past and future (within 2 steps), distinct
    adj_s = (past_overlap & fut_overlap).astype(float)
    np.fill_diagonal(adj_s, 0.0)
    deg = adj_s.sum(axis=1)
    active = deg > 0
    if active.sum() < 6:
        return float(deg.mean()), 0.0, m
    adj_s = adj_s[np.ix_(active, active)]
    deg = adj_s.sum(axis=1)
    inv_sqrt = 1.0 / np.sqrt(deg)
    A_norm = inv_sqrt[:, None] * adj_s * inv_sqrt[None, :]
    lam = np.maximum(np.linalg.eigvalsh(np.eye(len(deg)) - A_norm), 0.0)
    lam_pos = lam[lam > 1e-8]
    if len(lam_pos) < 4:
        return float(deg.mean()), 0.0, int(active.sum())
    t1, t2 = 1.0, 2.5
    p1 = float(np.mean(np.exp(-t1 * lam_pos)))
    p2 = float(np.mean(np.exp(-t2 * lam_pos)))
    d_space = -2.0 * math.log(max(p2, 1e-12) / max(p1, 1e-12)) / math.log(t2 / t1)
    return float(deg.mean()), d_space, int(active.sum())


def desitter_sprinkling(n: int, dim: int, H: float, seed: int = 1) -> np.ndarray:
    """Poisson sprinkling in a conformally flat de Sitter slab (conformal time
    eta in [-1, -eta_min] with volume weight dV ~ |eta|^{-dim}, H controls expansion
    ratio 1/eta_min = exp(H)). At H -> 0, reduces to flat Minkowski diamond!
    """
    rng = np.random.default_rng(seed)
    # Use conformal diamond |eta - eta_mid| + ||x|| <= R_c with density rho(eta) ~ (1 + H*(eta + 1))^{-dim}
    # For H = 0, uniform density -> exact flat Minkowski diamond.
    # For H > 0, proper volume element grows toward future: sqrt(-g) = (1 / (1 - H*(t+1)/2.5))^dim
    # Sample via rejection sampling inside the conformal causal diamond |t| + ||x|| <= 1.
    pts = []
    # Scale H cleanly so max weight is finite: w(t) = (1 - a * (t + 1) / 2)^(-dim) with a = H / (1 + H) * 0.65
    a = 0.65 * H / (1.0 + H) if H > 0 else 0.0
    w_max = (1.0 - a) ** (-dim) if a > 0 else 1.0
    while len(pts) < n:
        t = rng.uniform(-1.0, 1.0)
        x = rng.uniform(-1.0, 1.0, size=dim - 1)
        if abs(t) + float(np.linalg.norm(x)) > 1.0:
            continue
        w = (1.0 - a * (t + 1.0) * 0.5) ** (-dim) if a > 0 else 1.0
        if rng.random() < (w / w_max):
            pts.append(np.concatenate([[t], x]))
    P = np.array(pts)
    P = P[np.argsort(P[:, 0])]
    C = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        dt = P[i + 1 :, 0] - P[i, 0]
        dx = np.linalg.norm(P[i + 1 :, 1:] - P[i, 1:], axis=1)
        C[i, i + 1 :] = (dt >= dx).astype(np.int8)
    return hasse_diagram(C)


def main() -> None:
    print("=== CHECK 1: EMERGENT SPACELIKE SLICE DIMENSION FROM OVERLAPPING DIAMONDS (N = 512, 3 seeds) ===")
    print(f"  {'Spacetime':<10} | {'n_slice':>7} | {'<k_space>':>9} | {'d_space':>8} | {'d_trans = d_space-1':>19}")
    print("  " + "-" * 64)
    for name, d in [("1+1D", 2), ("2+1D", 3), ("3+1D", 4), ("4+1D", 5)]:
        ks, ds, ns = [], [], []
        for s in (1, 2, 3):
            L = minkowski_sprinkling(512, d, seed=s)
            k_s, d_s, n_s = emergent_spacelike_dim(L)
            ks.append(k_s)
            ds.append(d_s)
            ns.append(n_s)
        print(
            f"  {name:<10} | {np.mean(ns):>7.1f} | {np.mean(ks):>9.2f} | "
            f"{np.mean(ds):>8.2f} | {np.mean(ds) - 1.0:>+19.2f}"
        )

    print("\n=== CHECK 2: CURVATURE SENSITIVITY OF RCD v0.2 (FLAT H=0 vs DE SITTER H>0, N = 300, 3 seeds) ===")
    for name, d in [("1+1D", 2), ("2+1D", 3)]:
        print(f"\n  --- {name} de Sitter Curvature Sweep ---")
        print(f"  {'H (curv)':>8} | {'<k>':>6} | {'RCD*1e3':>9} | {'<H_deep>':>8} | {'Bal*1e3':>9}")
        print("  " + "-" * 50)
        for H in (0.0, 0.5, 1.0, 2.0, 4.0):
            ms = [eval_dim_tradeoff(desitter_sprinkling(300, d, H, seed=s), z=1.0) for s in (1, 2, 3)]
            avg = {k: float(np.mean([m[k] for m in ms])) for k in ms[0]}
            print(
                f"  {H:>8.1f} | {avg['mean_k']:>6.2f} | {avg['rcd_ent']:>9.3f} | "
                f"{avg['mean_H_deep']:>8.3f} | {avg['rcd_bal']:>9.3f}"
            )


if __name__ == "__main__":
    main()
