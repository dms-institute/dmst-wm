"""Paired 3+1D Experiment: Pure Weyl Curvature (Exact pp-Wave) vs. Pure Conformal Curvature (de Sitter).

Tests the falsifiable prediction from Check 2:
  - Pure conformal scaling (de Sitter, Weyl = 0) leaves RCD v0.2 nearly invariant.
  - Pure Weyl curvature (3+1D vacuum pp-wave: ds^2 = -dt^2 + dx^2 + dy^2 + dz^2 + eps*(x^2 - y^2)*du^2,
    det(g) = -1 identically, Ricci = 0, Weyl ~ eps) shears light cones!

Runs paired comparisons across 5 independent seeds at N = 400 in 3+1D.
"""

from __future__ import annotations

import numpy as np

from rcd_causal_sets import hasse_diagram
from rcd_v02_curvature_and_slice import desitter_sprinkling
from rcd_v02_dim_selection import eval_dim_tradeoff


def sample_3plus1_points(n: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    pts = []
    while len(pts) < n:
        t = rng.uniform(-1.0, 1.0)
        x = rng.uniform(-1.0, 1.0, size=3)
        if abs(t) + float(np.linalg.norm(x)) <= 1.0:
            pts.append(np.concatenate([[t], x]))
    P = np.array(pts)
    return P[np.argsort(P[:, 0])]


def ppwave_hasse_from_points(P: np.ndarray, eps: float) -> np.ndarray:
    """Exact-volume (det g = -1) 3+1D vacuum pp-wave causal set on fixed point cloud P:
    ds^2 = -dt^2 + dx^2 + dy^2 + dz^2 + eps * (x^2 - y^2) * du^2, u = (t - z)/sqrt(2).
    Uses exact segment-averaged quadrupole q_bar = int_0^1 (x(s)^2 - y(s)^2) ds.
    """
    n = P.shape[0]
    C = np.zeros((n, n), dtype=np.int8)
    t, x, y, z = P[:, 0], P[:, 1], P[:, 2], P[:, 3]
    for i in range(n - 1):
        dt = t[i + 1 :] - t[i]
        dx = x[i + 1 :] - x[i]
        dy = y[i + 1 :] - y[i]
        dz = z[i + 1 :] - z[i]
        du = (dt - dz) / np.sqrt(2.0)
        q_bar = (
            x[i] * x[i] + x[i] * x[i + 1 :] + x[i + 1 :] * x[i + 1 :]
            - (y[i] * y[i] + y[i] * y[i + 1 :] + y[i + 1 :] * y[i + 1 :])
        ) / 3.0
        ds2 = -(dt * dt) + dx * dx + dy * dy + dz * dz + eps * q_bar * (du * du)
        C[i, i + 1 :] = ((dt > 0.0) & (ds2 <= 0.0)).astype(np.int8)
    # Transitive closure (in case strong curvature breaks exact transitivity of the
    # straight-segment approximation) then Hasse reduction:
    for k in range(n):
        col = C[:, k]
        row = C[k, :]
        if col.any() and row.any():
            C |= np.outer(col, row).astype(np.int8)
    np.fill_diagonal(C, 0)
    return hasse_diagram(C)


def main() -> None:
    N = 400
    seeds = (1, 2, 3, 4, 5)
    amps = (0.0, 0.5, 1.0, 2.0, 4.0)

    print(f"=== 3+1D PURE WEYL (pp-WAVE, det g = -1, Ricci = 0) — PAIRED N = {N}, {len(seeds)} SEEDS ===")
    print(f"  {'eps (Weyl)':>10} | {'<k>':>6} | {'RCD*1e3 (mean±sd)':>18} | {'<H_deep>':>8} | {'Bal*1e3 (mean±sd)':>18}")
    print("  " + "-" * 72)
    clouds = [sample_3plus1_points(N, s) for s in seeds]
    weyl_base = None
    for eps in amps:
        ms = [eval_dim_tradeoff(ppwave_hasse_from_points(P, eps), z=1.0) for P in clouds]
        rcd = [m["rcd_ent"] for m in ms]
        bal = [m["rcd_bal"] for m in ms]
        h_d = [m["mean_H_deep"] for m in ms]
        ks = [m["mean_k"] for m in ms]
        if weyl_base is None:
            weyl_base = np.mean(bal)
        print(
            f"  {eps:>10.1f} | {np.mean(ks):>6.2f} | "
            f"{np.mean(rcd):>7.3f} ± {np.std(rcd):<7.3f} | "
            f"{np.mean(h_d):>8.3f} | "
            f"{np.mean(bal):>7.3f} ± {np.std(bal):<7.3f}"
        )

    print(f"\n=== 3+1D PURE CONFORMAL (de Sitter, Weyl = 0) — N = {N}, {len(seeds)} SEEDS ===")
    print(f"  {'H (Conf)':>10} | {'<k>':>6} | {'RCD*1e3 (mean±sd)':>18} | {'<H_deep>':>8} | {'Bal*1e3 (mean±sd)':>18}")
    print("  " + "-" * 72)
    for H in amps:
        ms = [eval_dim_tradeoff(desitter_sprinkling(N, 4, H, seed=s), z=1.0) for s in seeds]
        rcd = [m["rcd_ent"] for m in ms]
        bal = [m["rcd_bal"] for m in ms]
        h_d = [m["mean_H_deep"] for m in ms]
        ks = [m["mean_k"] for m in ms]
        print(
            f"  {H:>10.1f} | {np.mean(ks):>6.2f} | "
            f"{np.mean(rcd):>7.3f} ± {np.std(rcd):<7.3f} | "
            f"{np.mean(h_d):>8.3f} | "
            f"{np.mean(bal):>7.3f} ± {np.std(bal):<7.3f}"
        )


if __name__ == "__main__":
    main()
