"""Full 4-Test Physics Battery for RCD v0.2 on 3+1D Causal Sets (N = 360, 12 seeds).

Test 1 — Locality scale z-sweep (z in {0.25, 0.50, 0.75, 0.90, 1.00}):
         Checks whether -alpha*R Einstein-Hilbert sign survives at local z < 1.
Test 2 — Inhomogeneous localized curvature packet (asymptotically flat at slab edges):
         a(t) = a0 * (1 +/- delta * exp(-t^2 / (2*sigma^2))), sigma = 0.12.
Test 3 — Head-to-head Signal-to-Noise (SNR) benchmark vs. standard 4D Benincasa-Dowker
         action S_BD^(4) = (4/sqrt(6)) * (N - N0 + 9 N1 - 16 N2 + 8 N3) on the exact
         same cosh (R=+8.64), flat (R=0), cos (R=-8.64), Kasner (R=0, C!=0), and KR-3 posets.
Test 4 — Non-manifold suppression stability at local z = 0.50, 0.75, 1.00.
"""

from __future__ import annotations

import math
import numpy as np

from rcd_causal_sets import (
    build_er_dag,
    build_kr_poset,
    hasse_diagram,
    minkowski_sprinkling,
    transitive_closure,
)
from rcd_v02_dim_selection import eval_dim_tradeoff
from rcd_v02_exact_ppwave import boot_mean_ci
from rcd_v02_ricci_vs_weyl_torus import exact_kasner_hasse, sample_t_with_weight


def benincasa_dowker_4d(L: np.ndarray) -> float:
    """Standard 4D Benincasa-Dowker action (unsmeared):
    S_BD^(4) = (4/sqrt(6)) * (N - N0 + 9*N1 - 16*N2 + 8*N3),
    where N_k is the number of causal intervals [i, j] with exactly k interior elements.
    """
    n = L.shape[0]
    C = transitive_closure(L)
    C_int = C.astype(np.int32)
    # Number of strictly intermediate elements in [i, j]
    iv = C_int @ C_int
    causal = C > 0
    n0 = int(np.sum(causal & (iv == 0)))
    n1 = int(np.sum(causal & (iv == 1)))
    n2 = int(np.sum(causal & (iv == 2)))
    n3 = int(np.sum(causal & (iv == 3)))
    return (4.0 / math.sqrt(6.0)) * (n - n0 + 9 * n1 - 16 * n2 + 8 * n3)


def vol_matched_flrw_hasse(n: int, omega: float, sign: int, seed: int, t_half: float = 0.35) -> np.ndarray:
    ts = np.linspace(-t_half, t_half, 1001)
    if omega < 1e-12:
        a0 = 1.0
        P = sample_t_with_weight(n, t_half, lambda t: 1.0, 1.0, seed)
    elif sign > 0:
        a0 = float(np.mean(np.cosh(omega * ts) ** 3)) ** (-1.0 / 3.0)
        P = sample_t_with_weight(n, t_half, lambda t: math.cosh(omega * t) ** 3, math.cosh(omega * t_half) ** 3, seed)
    else:
        a0 = float(np.mean(np.cos(omega * ts) ** 3)) ** (-1.0 / 3.0)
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
                I_inv = (np.tanh(omega * t2) - math.tanh(omega * t1)) / (omega * a0 * a0)
            else:
                I_inv = (np.tan(omega * t2) - math.tan(omega * t1)) / (omega * a0 * a0)
            safe = dt > 1e-12
            w_iso = np.where(safe, dt / np.where(safe, I_inv, 1.0), 1.0)
            ds2 = -(dt * dt) + w_iso * dr2
        C[i, i + 1 :] = ((dt > 0.0) & (ds2 <= 0.0)).astype(np.int8)
    return hasse_diagram(C)


def localized_bump_hasse(n: int, delta: float, sigma: float, seed: int, t_half: float = 0.35) -> np.ndarray:
    """Inhomogeneous localized Gaussian bump a(t) = a0 * (1 + delta * exp(-t^2/(2*sigma^2))),
    volume-matched (<a^3> = 1) and asymptotically flat at t = +/- t_half.
    For delta > 0: a''(0) < 0 -> localized NEGATIVE Ricci peak R(0) < 0.
    For delta < 0: a''(0) > 0 -> localized POSITIVE Ricci peak R(0) > 0.
    Uses exact precomputed cumulative integral F(t) = int_{-t_half}^t a(s)^{-2} ds.
    """
    grid = np.linspace(-t_half, t_half, 4001)
    a_raw = 1.0 + delta * np.exp(-0.5 * (grid / sigma) ** 2)
    a0 = float(np.mean(a_raw**3)) ** (-1.0 / 3.0)
    a_grid = a0 * a_raw
    # Cumulative trapezoidal integral of a(t)^{-2}
    inv_a2 = 1.0 / (a_grid * a_grid)
    dt_g = grid[1] - grid[0]
    F_grid = np.concatenate([[0.0], np.cumsum(0.5 * (inv_a2[:-1] + inv_a2[1:]) * dt_g)])

    w_max = float(np.max(a_grid**3))
    P = sample_t_with_weight(
        n,
        t_half,
        lambda t: (a0 * (1.0 + delta * math.exp(-0.5 * (t / sigma) ** 2))) ** 3,
        w_max,
        seed,
    )
    t, x, y, z = P[:, 0], P[:, 1], P[:, 2], P[:, 3]
    F_pts = np.interp(t, grid, F_grid)
    C = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        dt = t[i + 1 :] - t[i]
        dx = np.minimum(np.abs(x[i + 1 :] - x[i]), 1.0 - np.abs(x[i + 1 :] - x[i]))
        dy = np.minimum(np.abs(y[i + 1 :] - y[i]), 1.0 - np.abs(y[i + 1 :] - y[i]))
        dz = np.minimum(np.abs(z[i + 1 :] - z[i]), 1.0 - np.abs(z[i + 1 :] - z[i]))
        dr2 = dx * dx + dy * dy + dz * dz
        I_inv = F_pts[i + 1 :] - F_pts[i]
        safe = (dt > 1e-12) & (I_inv > 1e-12)
        w_iso = np.where(safe, dt / np.where(safe, I_inv, 1.0), 1.0)
        ds2 = -(dt * dt) + w_iso * dr2
        C[i, i + 1 :] = ((dt > 0.0) & (ds2 <= 0.0)).astype(np.int8)
    return hasse_diagram(C)


def main() -> None:
    N = 360
    seeds = tuple(range(1, 13))  # 12 seeds

    # Pre-generate posets for Tests 1 & 3 (shared across z-sweep and BD benchmark)
    L_flat = [vol_matched_flrw_hasse(N, 0.0, 1, s) for s in seeds]
    L_cosh = [vol_matched_flrw_hasse(N, 1.2, +1, s) for s in seeds]  # R(0) = +8.64
    L_cos = [vol_matched_flrw_hasse(N, 1.2, -1, s) for s in seeds]   # R(0) = -8.64
    L_kas = [exact_kasner_hasse(N, 2.0, s) for s in seeds]           # R = 0, C != 0
    L_kr = [build_kr_poset(N, seed=s) for s in seeds]

    # =========================================================================
    # TEST 1: LOCALITY SCALE (z < 1) SWEEP
    # =========================================================================
    print("=== TEST 1: LOCALITY SCALE SWEEP (z = 0.25 .. 1.00, volume-matched R0 = ±8.64, N=360, 12 seeds) ===")
    print(f"  {'z':>5} | {'flat RCD*1e3':>12} | {'cosh (R>0) dRCD':>16} | {'cos (R<0) dRCD':>16} | {'SNR(cos-cosh)':>13}")
    print("  " + "-" * 74)
    for z in (0.25, 0.50, 0.75, 0.90, 1.00):
        vf = np.array([eval_dim_tradeoff(L, z=z)["rcd_ent"] for L in L_flat])
        vp = np.array([eval_dim_tradeoff(L, z=z)["rcd_ent"] for L in L_cosh])
        vn = np.array([eval_dim_tradeoff(L, z=z)["rcd_ent"] for L in L_cos])
        diff = vn - vp
        snr = float(diff.mean() / max(diff.std(ddof=1), 1e-12))
        print(
            f"  {z:>5.2f} | {vf.mean():>12.5f} | {(vp - vf).mean():>+16.5f} | "
            f"{(vn - vf).mean():>+16.5f} | {snr:>+13.2f}"
        )

    # =========================================================================
    # TEST 2: INHOMOGENEOUS LOCALIZED GAUSSIAN CURVATURE PACKET (sigma = 0.12)
    # =========================================================================
    print("\n=== TEST 2: INHOMOGENEOUS LOCALIZED CURVATURE BUMP (sigma=0.12, asymptotically flat edges, N=360, 12 seeds) ===")
    vf1 = np.array([eval_dim_tradeoff(L, z=1.0)["rcd_ent"] for L in L_flat])
    for delta in (0.10, 0.18):
        # delta > 0 -> a''(0) < 0 -> R(0) < 0; delta < 0 -> a''(0) > 0 -> R(0) > 0
        R0_mag = 6.0 * delta / (0.12 * 0.12)
        v_negR = np.array([eval_dim_tradeoff(localized_bump_hasse(N, +delta, 0.12, s), z=1.0)["rcd_ent"] for s in seeds])
        v_posR = np.array([eval_dim_tradeoff(localized_bump_hasse(N, -delta, 0.12, s), z=1.0)["rcd_ent"] for s in seeds])
        d_pos = v_posR - vf1
        d_neg = v_negR - vf1
        lp, hp = boot_mean_ci(d_pos)
        ln, hn = boot_mean_ci(d_neg)
        print(
            f"  |delta|={delta:.2f} (peak R0≈±{R0_mag:4.1f}): "
            f"pos-R bump = {d_pos.mean():>+7.4f} [{lp:>+7.4f},{hp:>+7.4f}] | "
            f"neg-R bump = {d_neg.mean():>+7.4f} [{ln:>+7.4f},{hn:>+7.4f}]"
        )

    # =========================================================================
    # TEST 3: HEAD-TO-HEAD vs. STANDARD 4D BENINCASA-DOWKER (BD) ACTION
    # =========================================================================
    print("\n=== TEST 3: HEAD-TO-HEAD BENCHMARK — RCD v0.2 vs. UNSMEARED 4D BENINCASA-DOWKER (N=360, 12 seeds) ===")
    rcd_f = vf1
    rcd_p = np.array([eval_dim_tradeoff(L, z=1.0)["rcd_ent"] for L in L_cosh])
    rcd_n = np.array([eval_dim_tradeoff(L, z=1.0)["rcd_ent"] for L in L_cos])
    rcd_k = np.array([eval_dim_tradeoff(L, z=1.0)["rcd_ent"] for L in L_kas])
    rcd_kr = np.array([eval_dim_tradeoff(L, z=1.0)["rcd_ent"] for L in L_kr])

    bd_f = np.array([benincasa_dowker_4d(L) for L in L_flat])
    bd_p = np.array([benincasa_dowker_4d(L) for L in L_cosh])
    bd_n = np.array([benincasa_dowker_4d(L) for L in L_cos])
    bd_k = np.array([benincasa_dowker_4d(L) for L in L_kas])
    bd_kr = np.array([benincasa_dowker_4d(L) for L in L_kr])

    def snr(a: np.ndarray, b: np.ndarray) -> float:
        d = a - b
        return float(abs(d.mean()) / max(d.std(ddof=1), 1e-12))

    print(f"  {'Metric':<16} | {'Flat mean±sd':>16} | {'SNR(cos vs cosh)':>16} | {'SNR(Kas vs flat)':>16} | {'SNR(flat vs KR)':>15}")
    print("  " + "-" * 88)
    print(
        f"  {'RCD v0.2 *1e3':<16} | {rcd_f.mean():>7.4f}±{rcd_f.std():<7.4f} | "
        f"{snr(rcd_n, rcd_p):>16.2f} | {snr(rcd_k, rcd_f):>16.2f} | {snr(rcd_f, rcd_kr):>15.2f}"
    )
    print(
        f"  {'4D BD (unsmeared)':<16} | {bd_f.mean():>7.1f}±{bd_f.std():<7.1f} | "
        f"{snr(bd_n, bd_p):>16.2f} | {snr(bd_k, bd_f):>16.2f} | {snr(bd_f, bd_kr):>15.2f}"
    )

    # =========================================================================
    # TEST 4: NON-MANIFOLD SUPPRESSION AT LOCAL z = 0.50, 0.75, 1.00 (N = 360)
    # =========================================================================
    print("\n=== TEST 4: NON-MANIFOLD SUPPRESSION STABILITY AT LOCAL z = 0.50, 0.75, 1.00 (N=360, 3 seeds) ===")
    g_list = [
        ("1+1D", [minkowski_sprinkling(N, 2, seed=s) for s in (1, 2, 3)]),
        ("2+1D", [minkowski_sprinkling(N, 3, seed=s) for s in (1, 2, 3)]),
        ("3+1D", [minkowski_sprinkling(N, 4, seed=s) for s in (1, 2, 3)]),
        ("KR-3", [build_kr_poset(N, seed=s) for s in (1, 2, 3)]),
        ("ER(0.15)", [build_er_dag(N, p=0.15, seed=s) for s in (1, 2, 3)]),
    ]
    print(f"  {'Geometry':<10} | {'Bal(z=0.50)*1e3':>15} | {'Bal(z=0.75)*1e3':>15} | {'Bal(z=1.00)*1e3':>15}")
    print("  " + "-" * 64)
    for name, Ls in g_list:
        vals = [float(np.mean([eval_dim_tradeoff(L, z=z)["rcd_bal"] for L in Ls])) for z in (0.50, 0.75, 1.00)]
        print(f"  {name:<10} | {vals[0]:>15.4f} | {vals[1]:>15.4f} | {vals[2]:>15.4f}")


if __name__ == "__main__":
    main()
