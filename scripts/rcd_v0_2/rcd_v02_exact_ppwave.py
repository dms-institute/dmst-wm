"""Exact Geodesic 3+1D Vacuum pp-Wave Test for RCD v0.2 (20 paired seeds, N = 320).

Uses the exact closed-form Synge world function 2*sigma(p1, p2) of the 3+1D
constant-profile vacuum pp-wave metric (det g = -1, Ricci = 0, pure Weyl ~ eps):
  ds^2 = -2 du dv + dx^2 + dy^2 + eps * (x^2 - y^2) du^2,
  u = (t - z)/sqrt(2), v = (t + z)/sqrt(2).

Inside the causal diamond |t| + ||x|| <= 1, max(du) <= sqrt(2), so for |eps| <= 3.0,
theta = sqrt(|eps|) * du <= sqrt(6) = 2.45 < pi (strictly conjugate-point-free!).

Tests:
  1. Exact +eps vs -eps symmetry across 20 independent Poisson point clouds.
  2. Paired sign test & 95% bootstrap CI of Delta RCD(eps) = RCD(eps) - RCD(0).
  3. Power-law exponent p in Delta RCD(eps) ~ c * |eps|^p (testing Weyl-squared p = 2).
"""

from __future__ import annotations

import math
import numpy as np

from rcd_causal_sets import hasse_diagram
from rcd_v02_dim_selection import eval_dim_tradeoff
from rcd_v02_weyl_vs_conformal import sample_3plus1_points


def exact_ppwave_hasse(P: np.ndarray, eps: float) -> np.ndarray:
    """Exact causal order and Hasse reduction in a 3+1D constant-profile vacuum pp-wave."""
    n = P.shape[0]
    t, x, y, z = P[:, 0], P[:, 1], P[:, 2], P[:, 3]
    u = (t - z) / math.sqrt(2.0)
    v = (t + z) / math.sqrt(2.0)
    # Sort by u (strictly increasing along every causal curve except null rays with du=0)
    order = np.argsort(u)
    u, v, x, y = u[order], v[order], x[order], y[order]

    C = np.zeros((n, n), dtype=np.int8)
    w = math.sqrt(abs(eps))
    for i in range(n - 1):
        du = u[i + 1 :] - u[i]
        dv = v[i + 1 :] - v[i]
        dx = x[i + 1 :] - x[i]
        dy = y[i + 1 :] - y[i]
        if abs(eps) < 1e-12:
            s2 = -2.0 * du * dv + dx * dx + dy * dy
        else:
            th = w * du
            # Safe limits for tiny th
            small = th < 1e-6
            th_safe = np.where(small, 1.0, th)
            # Defocusing factor: (th / sinh(th)) * [(q1^2 + q2^2) cosh(th) - 2 q1 q2]
            c_def = np.where(small, 1.0, th_safe / np.sinh(th_safe))
            ch = np.where(small, 1.0, np.cosh(th_safe))
            # Focusing factor: (th / sin(th)) * [(q1^2 + q2^2) cos(th) - 2 q1 q2]
            c_foc = np.where(small, 1.0, th_safe / np.sin(th_safe))
            cs = np.where(small, 1.0, np.cos(th_safe))

            x1, x2 = x[i], x[i + 1 :]
            y1, y2 = y[i], y[i + 1 :]
            if eps > 0:
                I_x = np.where(small, dx * dx, c_def * ((x1 * x1 + x2 * x2) * ch - 2.0 * x1 * x2))
                I_y = np.where(small, dy * dy, c_foc * ((y1 * y1 + y2 * y2) * cs - 2.0 * y1 * y2))
            else:
                I_x = np.where(small, dx * dx, c_foc * ((x1 * x1 + x2 * x2) * cs - 2.0 * x1 * x2))
                I_y = np.where(small, dy * dy, c_def * ((y1 * y1 + y2 * y2) * ch - 2.0 * y1 * y2))
            s2 = -2.0 * du * dv + I_x + I_y

        causal = (du > 0.0) & (s2 <= 0.0)
        C[i, i + 1 :] = causal.astype(np.int8)

    return hasse_diagram(C)


def boot_mean_ci(arr: np.ndarray, n_boot: int = 5000, seed: int = 123) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(arr), size=(n_boot, len(arr)))
    means = arr[idx].mean(axis=1)
    return float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def main() -> None:
    N = 320
    seeds = tuple(range(1, 21))
    eps_list = (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0)

    clouds = [sample_3plus1_points(N, s) for s in seeds]
    base_rcd = np.array([eval_dim_tradeoff(exact_ppwave_hasse(P, 0.0), z=1.0)["rcd_ent"] for P in clouds])
    base_bal = np.array([eval_dim_tradeoff(exact_ppwave_hasse(P, 0.0), z=1.0)["rcd_bal"] for P in clouds])

    print(f"=== EXACT GEODESIC 3+1D VACUUM pp-WAVE (N = {N}, {len(seeds)} PAIRED SEEDS, ZERO CONJUGATE POINTS) ===")
    print(f"  Flat Minkowski baseline (eps=0): RCD*1e3 = {base_rcd.mean():.4f} ± {base_rcd.std():.4f}, Bal*1e3 = {base_bal.mean():.4f}")
    print(f"  {'|eps|':>5} | {'dRCD(+eps)':>10} | {'dRCD(-eps)':>10} | {'sym dRCD (95% CI)':>24} | {'pos/40':>6} | {'sym dBal':>9}")
    print("  " + "-" * 80)

    sym_means = {}
    for eps in eps_list:
        if eps == 0.0:
            continue
        dp_rcd = np.array([eval_dim_tradeoff(exact_ppwave_hasse(P, +eps), z=1.0)["rcd_ent"] for P in clouds]) - base_rcd
        dm_rcd = np.array([eval_dim_tradeoff(exact_ppwave_hasse(P, -eps), z=1.0)["rcd_ent"] for P in clouds]) - base_rcd
        dp_bal = np.array([eval_dim_tradeoff(exact_ppwave_hasse(P, +eps), z=1.0)["rcd_bal"] for P in clouds]) - base_bal
        dm_bal = np.array([eval_dim_tradeoff(exact_ppwave_hasse(P, -eps), z=1.0)["rcd_bal"] for P in clouds]) - base_bal

        both_rcd = np.concatenate([dp_rcd, dm_rcd])
        sym_pair = 0.5 * (dp_rcd + dm_rcd)
        lo, hi = boot_mean_ci(sym_pair)
        sym_means[eps] = float(sym_pair.mean())
        sym_bal = float(0.5 * (dp_bal.mean() + dm_bal.mean()))
        print(
            f"  {eps:>5.1f} | {dp_rcd.mean():>+10.4f} | {dm_rcd.mean():>+10.4f} | "
            f"{sym_pair.mean():>+8.4f} [{lo:>+7.4f}, {hi:>+7.4f}] | "
            f"{int(np.sum(both_rcd > 0)):>3d}/40 | {sym_bal:>+9.4f}"
        )

    # Fit log-log power law Delta RCD ~ c * eps^p over positive mean shifts
    xs = np.array([e for e in eps_list if e >= 1.0 and sym_means[e] > 0])
    ys = np.array([sym_means[e] for e in xs])
    if len(xs) >= 2:
        p_fit, log_c = np.polyfit(np.log(xs), np.log(ys), 1)
        r2 = float(np.corrcoef(np.log(xs), np.log(ys))[0, 1] ** 2)
        print(f"\n  Power-law fit (|eps| in {xs.tolist()}): Delta RCD ~ {math.exp(log_c):.5f} * |eps|^{p_fit:.3f} (R^2 = {r2:.4f})")


if __name__ == "__main__":
    main()
