"""Exact Ricci-Sign Falsification Test on Boundary-Free T^3 (N = 360, 15 seeds).

Compares two time-symmetric, conformally flat (Weyl = 0, shear = 0) FLRW metrics
on T^3 = [0,1)^3, t in [-0.35, 0.35], with exact proper-volume sprinkling and
exact closed-form geodesics:

  1. Positive Ricci (R > 0 everywhere, R(0) = +6 w^2):
       a(t) = cosh(w t),  sqrt(-g) = cosh^3(w t),  int a^{-2} dt = Delta(tanh(w t)) / w
  2. Negative Ricci (R < 0 everywhere for |w t| < pi/4, R(0) = -6 w^2):
       a(t) = cos(w t),   sqrt(-g) = cos^3(w t),   int a^{-2} dt = Delta(tan(w t)) / w

Falsification:
  - Linear Einstein-Hilbert (-alpha * R): cos (R<0) gives +Delta RCD, cosh (R>0) gives -Delta RCD.
  - Quadratic (-alpha * R^2): BOTH cos and cosh give -Delta RCD.
"""

from __future__ import annotations

import math
import numpy as np

from rcd_causal_sets import hasse_diagram
from rcd_v02_dim_selection import eval_dim_tradeoff
from rcd_v02_exact_ppwave import boot_mean_ci
from rcd_v02_ricci_vs_weyl_torus import sample_t_with_weight


def exact_trig_flrw_hasse(n: int, omega: float, sign: int, seed: int, t_half: float = 0.35) -> np.ndarray:
    """sign = +1 -> cosh (R > 0); sign = -1 -> cos (R < 0); omega = 0 -> flat."""
    if omega < 1e-12:
        P = sample_t_with_weight(n, t_half, lambda t: 1.0, 1.0, seed)
    elif sign > 0:
        w_max = math.cosh(omega * t_half) ** 3
        P = sample_t_with_weight(n, t_half, lambda t: math.cosh(omega * t) ** 3, w_max, seed)
    else:
        assert omega * t_half < math.pi / 4.0, "Stay strictly inside R < 0 regime"
        P = sample_t_with_weight(n, t_half, lambda t: math.cos(omega * t) ** 3, 1.0, seed)

    t, x, y, z = P[:, 0], P[:, 1], P[:, 2], P[:, 3]
    C = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        dt = t[i + 1 :] - t[i]
        dx = np.minimum(np.abs(x[i + 1 :] - x[i]), 1.0 - np.abs(x[i + 1 :] - x[i]))
        dy = np.minimum(np.abs(y[i + 1 :] - y[i]), 1.0 - np.abs(y[i + 1 :] - y[i]))
        dz = np.minimum(np.abs(z[i + 1 :] - z[i]), 1.0 - np.abs(z[i + 1 :] - z[i]))
        dr2 = dx * dx + dy * dy + dz * dz
        if omega < 1e-12:
            ds2 = -(dt * dt) + dr2
        else:
            t1, t2 = t[i], t[i + 1 :]
            if sign > 0:
                I_inv = (np.tanh(omega * t2) - math.tanh(omega * t1)) / omega
            else:
                I_inv = (np.tan(omega * t2) - math.tan(omega * t1)) / omega
            safe = dt > 1e-12
            w_iso = np.where(safe, dt / np.where(safe, I_inv, 1.0), 1.0)
            ds2 = -(dt * dt) + w_iso * dr2
        C[i, i + 1 :] = ((dt > 0.0) & (ds2 <= 0.0)).astype(np.int8)
    return hasse_diagram(C)


def main() -> None:
    N = 360
    seeds = tuple(range(1, 16))  # 15 seeds
    base = np.array([eval_dim_tradeoff(exact_trig_flrw_hasse(N, 0.0, 1, s), z=1.0)["rcd_ent"] for s in seeds])

    print(f"=== EXACT RICCI-SIGN TEST ON T^3 (N = {N}, {len(seeds)} SEEDS, WEYL = 0) ===")
    print(f"  Flat T^3 baseline: RCD*1e3 = {base.mean():.4f} ± {base.std():.4f}\n")
    print(f"  {'omega':>5} | {'R(0)':>7} | {'cosh (R>0): dRCD [95% CI]':>28} | {'cos (R<0): dRCD [95% CI]':>28} | {'cos - cosh':>10}")
    print("  " + "-" * 92)
    for w in (0.8, 1.2, 1.6, 1.8):
        v_pos = np.array([eval_dim_tradeoff(exact_trig_flrw_hasse(N, w, +1, s), z=1.0)["rcd_ent"] for s in seeds])
        v_neg = np.array([eval_dim_tradeoff(exact_trig_flrw_hasse(N, w, -1, s), z=1.0)["rcd_ent"] for s in seeds])
        d_pos = v_pos - base
        d_neg = v_neg - base
        lo_p, hi_p = boot_mean_ci(d_pos)
        lo_n, hi_n = boot_mean_ci(d_neg)
        diff_nc = v_neg - v_pos
        print(
            f"  {w:>5.1f} | ±{6*w*w:>5.1f} | "
            f"{d_pos.mean():>+7.4f} [{lo_p:>+7.4f}, {hi_p:>+7.4f}] | "
            f"{d_neg.mean():>+7.4f} [{lo_n:>+7.4f}, {hi_n:>+7.4f}] | "
            f"{diff_nc.mean():>+10.4f}"
        )


if __name__ == "__main__":
    main()
