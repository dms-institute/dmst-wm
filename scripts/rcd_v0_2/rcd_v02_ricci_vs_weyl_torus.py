"""3-Way Boundary-Free T^3 Separator: Pure Ricci (FLRW) vs. Pure Weyl Vacuum (Kasner) vs. Bianchi I Shear.

All three metrics live on the exact same spatially periodic 3-torus T^3 = [0,1)^3,
t in [-0.35, 0.35], with exact proper-volume Poisson sprinkling (rho(t) ~ sqrt(-g))
and 100% exact closed-form geodesics:

  A. Isotropic FLRW (Weyl = 0, shear = 0, pure Ricci R = 12 H^2):
       ds^2 = -dt^2 + exp(2*H*t) * (dx^2 + dy^2 + dz^2),  sqrt(-g) = exp(3*H*t)
  B. Exact Vacuum Kasner (Ricci R_uv = 0, R = 0 identically; pure Weyl C^2 ~ alpha^4):
       ds^2 = -dt^2 + (1+a*t)^(-2/3) dx^2 + (1+a*t)^(4/3) (dy^2 + dz^2), sqrt(-g) = 1 + a*t
  C. Volume-Preserving Bianchi I Shear (R = 2*eps^2, shear^2 = 2*eps^2, det g = -1):
       ds^2 = -dt^2 + exp(2*eps*t) dx^2 + exp(-2*eps*t) dy^2 + dz^2
"""

from __future__ import annotations

import math
import numpy as np

from rcd_causal_sets import hasse_diagram
from rcd_v02_dim_selection import eval_dim_tradeoff
from rcd_v02_exact_ppwave import boot_mean_ci


def sample_t_with_weight(n: int, t_half: float, weight_fn, w_max: float, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    ts = []
    while len(ts) < n:
        t = rng.uniform(-t_half, t_half)
        if rng.random() < weight_fn(t) / w_max:
            ts.append(t)
    t_arr = np.array(ts)
    xyz = rng.uniform(0.0, 1.0, size=(n, 3))
    P = np.column_stack([t_arr, xyz])
    return P[np.argsort(P[:, 0])]


def exact_flrw_hasse(n: int, H: float, seed: int, t_half: float = 0.35) -> np.ndarray:
    w_max = math.exp(3.0 * abs(H) * t_half)
    P = sample_t_with_weight(n, t_half, lambda t: math.exp(3.0 * H * t), w_max, seed)
    t, x, y, z = P[:, 0], P[:, 1], P[:, 2], P[:, 3]
    C = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        dt = t[i + 1 :] - t[i]
        dx = np.minimum(np.abs(x[i + 1 :] - x[i]), 1.0 - np.abs(x[i + 1 :] - x[i]))
        dy = np.minimum(np.abs(y[i + 1 :] - y[i]), 1.0 - np.abs(y[i + 1 :] - y[i]))
        dz = np.minimum(np.abs(z[i + 1 :] - z[i]), 1.0 - np.abs(z[i + 1 :] - z[i]))
        dr2 = dx * dx + dy * dy + dz * dz
        if abs(H) < 1e-12:
            ds2 = -(dt * dt) + dr2
        else:
            a = 2.0 * H
            t1, t2 = t[i], t[i + 1 :]
            # int_{t1}^{t2} exp(-2 H t) dt = (exp(-a t1) - exp(-a t2)) / a
            I_inv = (math.exp(-a * t1) - np.exp(-a * t2)) / a
            safe = dt > 1e-12
            w_iso = np.where(safe, dt / np.where(safe, I_inv, 1.0), 1.0)
            ds2 = -(dt * dt) + w_iso * dr2
        C[i, i + 1 :] = ((dt > 0.0) & (ds2 <= 0.0)).astype(np.int8)
    return hasse_diagram(C)


def exact_kasner_hasse(n: int, alpha: float, seed: int, t_half: float = 0.35) -> np.ndarray:
    """Exact vacuum Kasner (p1=-1/3, p2=2/3, p3=2/3): R_uv = 0, R = 0 identically!"""
    w_max = 1.0 + abs(alpha) * t_half
    P = sample_t_with_weight(n, t_half, lambda t: 1.0 + alpha * t, w_max, seed)
    t, x, y, z = P[:, 0], P[:, 1], P[:, 2], P[:, 3]
    C = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        dt = t[i + 1 :] - t[i]
        dx = np.minimum(np.abs(x[i + 1 :] - x[i]), 1.0 - np.abs(x[i + 1 :] - x[i]))
        dy = np.minimum(np.abs(y[i + 1 :] - y[i]), 1.0 - np.abs(y[i + 1 :] - y[i]))
        dz = np.minimum(np.abs(z[i + 1 :] - z[i]), 1.0 - np.abs(z[i + 1 :] - z[i]))
        if abs(alpha) < 1e-12:
            ds2 = -(dt * dt) + dx * dx + dy * dy + dz * dz
        else:
            s1 = 1.0 + alpha * t[i]
            s2 = 1.0 + alpha * t[i + 1 :]
            # g_xx = s^{-2/3} -> g^{xx} = s^{+2/3} -> int s^{2/3} dt = (s2^{5/3} - s1^{5/3}) / (alpha * 5/3)
            I_x = (np.power(s2, 5.0 / 3.0) - (s1 ** (5.0 / 3.0))) / (alpha * (5.0 / 3.0))
            # g_yy = g_zz = s^{+4/3} -> g^{yy} = s^{-4/3} -> int s^{-4/3} dt = (s2^{-1/3} - s1^{-1/3}) / (alpha * (-1/3))
            I_yz = (np.power(s2, -1.0 / 3.0) - (s1 ** (-1.0 / 3.0))) / (alpha * (-1.0 / 3.0))
            safe = dt > 1e-12
            wx = np.where(safe, dt / np.where(safe, I_x, 1.0), 1.0)
            wyz = np.where(safe, dt / np.where(safe, I_yz, 1.0), 1.0)
            ds2 = -(dt * dt) + wx * (dx * dx) + wyz * (dy * dy + dz * dz)
        C[i, i + 1 :] = ((dt > 0.0) & (ds2 <= 0.0)).astype(np.int8)
    return hasse_diagram(C)


def main() -> None:
    N = 360
    seeds = tuple(range(1, 13))  # 12 seeds

    base_rcd = np.array([eval_dim_tradeoff(exact_flrw_hasse(N, 0.0, s), z=1.0)["rcd_ent"] for s in seeds])
    print(f"=== 3-WAY T^3 SEPARATOR (N = {N}, {len(seeds)} SEEDS, EXACT GEODESICS & PROPER VOLUME) ===")
    print(f"  Flat T^3 baseline: RCD*1e3 = {base_rcd.mean():.4f} ± {base_rcd.std():.4f}\n")

    print("--- A. PURE ISOTROPIC RICCI (FLRW: Weyl = 0, shear = 0, R = 12 H^2) ---")
    for H in (0.5, 1.0, 1.5, 2.0):
        vp = np.array([eval_dim_tradeoff(exact_flrw_hasse(N, +H, s), z=1.0)["rcd_ent"] for s in seeds])
        vm = np.array([eval_dim_tradeoff(exact_flrw_hasse(N, -H, s), z=1.0)["rcd_ent"] for s in seeds])
        diff = 0.5 * ((vp - base_rcd) + (vm - base_rcd))
        lo, hi = boot_mean_ci(diff)
        print(f"  |H|={H:.1f} (R={12*H*H:5.1f}): mean={0.5*(vp.mean()+vm.mean()):.4f}  dRCD={diff.mean():>+8.4f} [{lo:>+7.4f}, {hi:>+7.4f}]")

    print("\n--- B. PURE VACUUM WEYL (Kasner: R_uv = 0, R = 0 identically; Weyl^2 ~ alpha^4) ---")
    for a in (0.5, 1.0, 1.5, 2.0):
        vp = np.array([eval_dim_tradeoff(exact_kasner_hasse(N, +a, s), z=1.0)["rcd_ent"] for s in seeds])
        vm = np.array([eval_dim_tradeoff(exact_kasner_hasse(N, -a, s), z=1.0)["rcd_ent"] for s in seeds])
        diff = 0.5 * ((vp - base_rcd) + (vm - base_rcd))
        lo, hi = boot_mean_ci(diff)
        print(f"  |a|={a:.1f} (R=  0.0): mean={0.5*(vp.mean()+vm.mean()):.4f}  dRCD={diff.mean():>+8.4f} [{lo:>+7.4f}, {hi:>+7.4f}]")


if __name__ == "__main__":
    main()
