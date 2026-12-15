"""Boundary-Free Bulk Curvature Test on Periodic 3-Torus T^3 (N = 360, 15 paired seeds).

Uses the spatially homogeneous, exact-volume (det g = -1) anisotropic 3+1D metric
on a spatially periodic 3-torus T^3 = [0, 1)^3 (ZERO spatial boundaries!):
  ds^2 = -dt^2 + exp(+2*eps*t) dx^2 + exp(-2*eps*t) dy^2 + dz^2,  t in [-0.35, 0.35].

Exact geodesic causal condition (conserved spatial momenta p_i = g_ii * dx_i/dt):
  -dt^2 + (dt / I_-) * dx^2 + (dt / I_+) * dy^2 + dz^2 <= 0,
where I_-(t1, t2) = int_{t1}^{t2} exp(-2*eps*t) dt and I_+(t1, t2) = int_{t1}^{t2} exp(+2*eps*t) dt.
Swapping x <-> y maps +eps -> -eps identically. Shear^2 = 2*eps^2; Weyl^2 ~ eps^4.
"""

from __future__ import annotations

import math
import numpy as np

from rcd_causal_sets import hasse_diagram
from rcd_v02_dim_selection import eval_dim_tradeoff
from rcd_v02_exact_ppwave import boot_mean_ci


def sample_torus_slab(n: int, seed: int, t_half: float = 0.35) -> np.ndarray:
    rng = np.random.default_rng(seed)
    t = rng.uniform(-t_half, t_half, size=n)
    xyz = rng.uniform(0.0, 1.0, size=(n, 3))
    P = np.column_stack([t, xyz])
    return P[np.argsort(P[:, 0])]


def exact_torus_shear_hasse(P: np.ndarray, eps: float) -> np.ndarray:
    n = P.shape[0]
    t, x, y, z = P[:, 0], P[:, 1], P[:, 2], P[:, 3]
    C = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        dt = t[i + 1 :] - t[i]
        # Minimum periodic wrap distance on T^3 = [0, 1)^3
        dx = np.abs(x[i + 1 :] - x[i])
        dx = np.minimum(dx, 1.0 - dx)
        dy = np.abs(y[i + 1 :] - y[i])
        dy = np.minimum(dy, 1.0 - dy)
        dz = np.abs(z[i + 1 :] - z[i])
        dz = np.minimum(dz, 1.0 - dz)

        if abs(eps) < 1e-12:
            ds2 = -(dt * dt) + dx * dx + dy * dy + dz * dz
        else:
            a = 2.0 * eps
            # I_- = int_{t1}^{t2} e^{-a t} dt = (e^{-a t1} - e^{-a t2}) / a
            # I_+ = int_{t1}^{t2} e^{+a t} dt = (e^{+a t2} - e^{+a t1}) / a
            t1 = t[i]
            t2 = t[i + 1 :]
            I_minus = (math.exp(-a * t1) - np.exp(-a * t2)) / a
            I_plus = (np.exp(a * t2) - math.exp(a * t1)) / a
            safe = dt > 1e-12
            wx = np.where(safe, dt / np.where(safe, I_minus, 1.0), 1.0)
            wy = np.where(safe, dt / np.where(safe, I_plus, 1.0), 1.0)
            ds2 = -(dt * dt) + wx * (dx * dx) + wy * (dy * dy) + (dz * dz)

        C[i, i + 1 :] = ((dt > 0.0) & (ds2 <= 0.0)).astype(np.int8)
    return hasse_diagram(C)


def main() -> None:
    N = 360
    seeds = tuple(range(1, 16))  # 15 paired seeds -> 30 signed tests per |eps|
    clouds = [sample_torus_slab(N, s) for s in seeds]

    base_m = [eval_dim_tradeoff(exact_torus_shear_hasse(P, 0.0), z=1.0) for P in clouds]
    base_rcd = np.array([m["rcd_ent"] for m in base_m])
    base_bal = np.array([m["rcd_bal"] for m in base_m])

    print(f"=== BOUNDARY-FREE 3-TORUS (T^3) EXACT SHEAR/WEYL TEST (N = {N}, {len(seeds)} PAIRED SEEDS, det g = -1) ===")
    print(f"  Flat T^3 baseline (eps=0): RCD*1e3 = {base_rcd.mean():.4f} ± {base_rcd.std():.4f}, Bal*1e3 = {base_bal.mean():.4f}")
    print(f"  {'|eps|':>5} | {'dRCD(+eps)':>10} | {'dRCD(-eps)':>10} | {'sym dRCD (95% CI)':>24} | {'pos/30':>6} | {'sym dBal':>9}")
    print("  " + "-" * 80)

    sym_means = {}
    for eps in (0.5, 1.0, 1.5, 2.0):
        dp = np.array([eval_dim_tradeoff(exact_torus_shear_hasse(P, +eps), z=1.0)["rcd_ent"] for P in clouds]) - base_rcd
        dm = np.array([eval_dim_tradeoff(exact_torus_shear_hasse(P, -eps), z=1.0)["rcd_ent"] for P in clouds]) - base_rcd
        bp = np.array([eval_dim_tradeoff(exact_torus_shear_hasse(P, +eps), z=1.0)["rcd_bal"] for P in clouds]) - base_bal
        bm = np.array([eval_dim_tradeoff(exact_torus_shear_hasse(P, -eps), z=1.0)["rcd_bal"] for P in clouds]) - base_bal
        sp = 0.5 * (dp + dm)
        lo, hi = boot_mean_ci(sp, n_boot=5000, seed=123)
        sym_means[eps] = float(sp.mean())
        pos = int(np.sum(np.concatenate([dp, dm]) > 0))
        print(
            f"  {eps:>5.1f} | {dp.mean():>+10.4f} | {dm.mean():>+10.4f} | "
            f"{sp.mean():>+8.4f} [{lo:>+7.4f}, {hi:>+7.4f}] | "
            f"{pos:>3d}/30 | {0.5 * (bp.mean() + bm.mean()):>+9.4f}"
        )

    xs = np.array([e for e in (0.5, 1.0, 1.5, 2.0) if sym_means[e] > 0])
    ys = np.array([sym_means[e] for e in xs])
    if len(xs) >= 2:
        p_fit, log_c = np.polyfit(np.log(xs), np.log(ys), 1)
        r2 = float(np.corrcoef(np.log(xs), np.log(ys))[0, 1] ** 2)
        print(f"\n  Power-law fit: Delta RCD ~ {math.exp(log_c):.5f} * |eps|^{p_fit:.3f} (R^2 = {r2:.4f})")


if __name__ == "__main__":
    main()
