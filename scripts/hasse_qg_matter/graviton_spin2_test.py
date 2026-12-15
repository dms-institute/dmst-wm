#!/usr/bin/env python3
"""
3+1D Spin-2 Graviton Dispersion, Diffeomorphism Zero-Mode, Helicity-2 Isotropy,
Massless Null-Cone vs Weyl Turn-On, and Universal G_ind (GHY Factor 1/2) on Periodic T^3.

Usage:
  python3 graviton_spin2_test.py          # Full paper parameters (N=340, 16 paired seeds)
  python3 graviton_spin2_test.py --quick  # Fast verification (N=200, 6 paired seeds)
"""
import argparse
import time
import numpy as np


def min_image(d, L):
    return d - L * np.round(d / L)


def causal_unimodular_tt_exact_geodesic(pts, Lbox, eps, omega, kz, pol="+"):
    """
    Exact Killing-geodesic causal order on T^3 x [-T, T] for the unimodular (det g = -1)
    transverse-traceless metric:
      ds^2 = -dt^2 + dz^2 + [dx dy] exp(h(t,z) * sigma_{3 or 1}) [dx dy]^T
    with h(t, z) = eps * cos(omega * t - kz * z) and exact Ricci scalar
      R(t, z) = +(1/2) * (h_t^2 - h_z^2).
    Uses exact Killing-momentum integration for (x, y) plus exact O(eps^2) variational
    midpoint bending in (t, z).
    """
    t, x, y, z = pts[:, 0], pts[:, 1], pts[:, 2], pts[:, 3]
    dt = t[None, :] - t[:, None]
    dx = min_image(x[None, :] - x[:, None], Lbox)
    dy = min_image(y[None, :] - y[:, None], Lbox)
    dz = min_image(z[None, :] - z[:, None], Lbox)

    if eps == 0.0:
        return (dt > 0.0) & (dt * dt >= dx * dx + dy * dy + dz * dz)

    gl_u = [0.046910077, 0.230765345, 0.5, 0.769234655, 0.953089923]
    gl_w = [0.118463443, 0.239314335, 0.284444444, 0.239314335, 0.118463443]

    if pol == "+":
        inv_xx = np.zeros_like(dt)
        inv_yy = np.zeros_like(dt)
        h_vals, sh_vals = [], []
        for u, w in zip(gl_u, gl_w):
            phase = omega * (t[:, None] + u * dt) - kz * (z[:, None] + u * dz)
            h = eps * np.cos(phase)
            sh = -eps * np.sin(phase)
            inv_xx += w * np.exp(-h)
            inv_yy += w * np.exp(+h)
            h_vals.append(h)
            sh_vals.append(sh)
        px = dx / inv_xx
        py = dy / inv_yy
        spatial = dz * dz + (dx * dx) / inv_xx + (dy * dy) / inv_yy
        F_phase = np.zeros_like(dt)
        for u, w, h, sh in zip(gl_u, gl_w, h_vals, sh_vals):
            dS_dh = (px * px) * np.exp(-h) - (py * py) * np.exp(+h)
            F_phase += w * (4.0 * u * (1.0 - u)) * sh * dS_dh
        F_t = omega * F_phase
        F_z = -kz * F_phase
        S_geo = -dt * dt + spatial + (3.0 / 64.0) * (F_t * F_t - F_z * F_z)
        return (dt > 0.0) & (S_geo <= 0.0)
    else:
        c_ch = np.zeros_like(dt)
        c_sh = np.zeros_like(dt)
        h_vals, sh_vals = [], []
        for u, w in zip(gl_u, gl_w):
            phase = omega * (t[:, None] + u * dt) - kz * (z[:, None] + u * dz)
            h = eps * np.cos(phase)
            sh = -eps * np.sin(phase)
            c_ch += w * np.cosh(h)
            c_sh += w * np.sinh(h)
            h_vals.append(h)
            sh_vals.append(sh)
        det_inv = c_ch * c_ch - c_sh * c_sh
        px = (c_ch * dx + c_sh * dy) / det_inv
        py = (c_sh * dx + c_ch * dy) / det_inv
        spatial = dz * dz + (c_ch * (dx * dx + dy * dy) + 2.0 * c_sh * dx * dy) / det_inv
        F_phase = np.zeros_like(dt)
        for u, w, h, sh in zip(gl_u, gl_w, h_vals, sh_vals):
            dS_dh = -(np.sinh(h) * (px * px + py * py) - 2.0 * np.cosh(h) * px * py)
            F_phase += w * (4.0 * u * (1.0 - u)) * sh * dS_dh
        F_t = omega * F_phase
        F_z = -kz * F_phase
        S_geo = -dt * dt + spatial + (3.0 / 64.0) * (F_t * F_t - F_z * F_z)
        return (dt > 0.0) & (S_geo <= 0.0)


def hasse_from_C(C):
    Ci = C.astype(np.int32)
    return (C & ((Ci @ Ci) == 0)).astype(np.float64)


def sj_trace(L, rho, m=1.0):
    N = L.shape[0]
    a4 = np.sqrt(rho) / (2.0 * np.pi * np.sqrt(6.0))
    b4 = -(m * m) / rho
    I = np.eye(N)
    inv_M = np.linalg.solve(I - (b4 * a4) * L, I)
    G_R = a4 * (L @ inv_M)
    Delta = G_R - G_R.T
    ev = np.linalg.eigvalsh(1j * Delta)
    return float(np.sum(ev[ev > 1e-12])), int(np.sum(L))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()

    t0 = time.time()
    N = 200 if args.quick else 340
    n_seeds = 6 if args.quick else 16
    Lbox = 1.0
    T = 0.22
    V4 = (2.0 * T) * (Lbox ** 3)
    rho = N / V4
    kz = 2.0 * np.pi / Lbox
    eps = 0.35

    print(f"=== 3+1D SPIN-2 GRAVITON DISPERSION & G_ind UNIVERSALITY (N={N}, seeds={n_seeds}) ===")

    # 1. Discrete diffeomorphism zero-mode
    rng0 = np.random.default_rng(42)
    pts0 = np.column_stack([rng0.uniform(-T, T, size=N), rng0.uniform(-0.5 * Lbox, 0.5 * Lbox, size=(N, 3))])
    pts0 = pts0[np.argsort(pts0[:, 0])]
    L0 = hasse_from_C(causal_unimodular_tt_exact_geodesic(pts0, Lbox, 0.0, 0.0, kz))
    tr0, _ = sj_trace(L0, rho)
    perm = rng0.permutation(N)
    trp, _ = sj_trace(L0[np.ix_(perm, perm)], rho)
    print(f"\n1. Diffeomorphism (relabeling) invariance: |Delta Tr(W_SJ)| = {abs(trp - tr0):.3e}")

    # 2. Spin-2 dispersion sweep (+ and x polarizations) on T^3
    base_pts, base_tr = [], []
    for s in range(n_seeds):
        rng = np.random.default_rng(1000 + s)
        pts = np.column_stack([rng.uniform(-T, T, size=N), rng.uniform(-0.5 * Lbox, 0.5 * Lbox, size=(N, 3))])
        pts = pts[np.argsort(pts[:, 0])]
        L = hasse_from_C(causal_unimodular_tt_exact_geodesic(pts, Lbox, 0.0, 0.0, kz))
        tr, _ = sj_trace(L, rho)
        base_pts.append(pts)
        base_tr.append(tr)

    ratios = [0.0, 0.5, 0.8, 1.0, 1.2, 1.4, 1.6]
    R_list, dp_list, dx_list = [], [], []
    print("\n2. Unimodular TT Spin-2 Dispersion (det g = -1 identically):")
    print(f"  {'w/k':>5s} | {'<R>_exact':>9s} | {'dTr(W) [+]':>17s} | {'dTr(W) [x]':>17s}")
    for r in ratios:
        om = r * kz
        dp, dx = [], []
        for s in range(n_seeds):
            pts = base_pts[s]
            tp_avg = 0.5 * sum(sj_trace(hasse_from_C(causal_unimodular_tt_exact_geodesic(pts, Lbox, sg * eps, om, kz, "+")), rho)[0] for sg in (+1.0, -1.0))
            tx_avg = 0.5 * sum(sj_trace(hasse_from_C(causal_unimodular_tt_exact_geodesic(pts, Lbox, sg * eps, om, kz, "x")), rho)[0] for sg in (+1.0, -1.0))
            dp.append(tp_avg - base_tr[s])
            dx.append(tx_avg - base_tr[s])
        mp, sp = float(np.mean(dp)), float(np.std(dp, ddof=1) / np.sqrt(n_seeds))
        mx, sx = float(np.mean(dx)), float(np.std(dx, ddof=1) / np.sqrt(n_seeds))
        R_ex = 0.25 * (eps ** 2) * (om * om - kz * kz)
        R_list.append(R_ex); dp_list.append(mp); dx_list.append(mx)
        print(f"  {r:5.2f} | {R_ex:+9.4f} | {mp:+7.3f} ± {sp:5.3f} | {mx:+7.3f} ± {sx:5.3f}")

    R_arr, dp_arr, dx_arr = np.array(R_list), np.array(dp_list), np.array(dx_list)
    r_p = float(np.corrcoef(R_arr, dp_arr)[0, 1])
    r_x = float(np.corrcoef(R_arr, dx_arr)[0, 1])
    r_iso = float(np.corrcoef(dp_arr, dx_arr)[0, 1])
    slope_spin2, _ = np.polyfit(R_arr, 0.5 * (dp_arr + dx_arr), 1)

    # 3. Matching FLRW slope on the exact same T^3 box
    flrw_R0 = [-3.0, -1.5, 0.0, +1.5, +3.0]
    flrw_R_avg, flrw_tr = [], []
    for R0 in flrw_R0:
        c_curv = R0 / 12.0
        tg = np.linspace(-T, T, 2001)
        ag = 1.0 + c_curv * tg * tg
        a3 = ag ** 3
        L_eff = Lbox / (float(np.mean(a3)) ** (1.0 / 3.0))
        cdf = np.cumsum(a3); cdf = (cdf - cdf[0]) / (cdf[-1] - cdf[0])
        eta_g = np.cumsum(1.0 / ag) * (tg[1] - tg[0])
        Rg = 6.0 * (2.0 * c_curv / ag + (2.0 * c_curv * tg / ag) ** 2)
        flrw_R_avg.append(float(np.sum(Rg * a3) / np.sum(a3)))
        trs = []
        for s in range(n_seeds):
            rng = np.random.default_rng(2000 + s)
            pts = np.column_stack([np.interp(rng.uniform(0.0, 1.0, size=N), cdf, tg),
                                   rng.uniform(-0.5 * L_eff, 0.5 * L_eff, size=(N, 3))])
            pts = pts[np.argsort(pts[:, 0])]
            eta_p = np.interp(pts[:, 0], tg, eta_g)
            deta = eta_p[None, :] - eta_p[:, None]
            dx = min_image(pts[None, :, 1] - pts[:, None, 1], L_eff)
            dy = min_image(pts[None, :, 2] - pts[:, None, 2], L_eff)
            dz = min_image(pts[None, :, 3] - pts[:, None, 3], L_eff)
            Cf = (deta > 0.0) & (deta * deta >= dx * dx + dy * dy + dz * dz)
            trs.append(sj_trace(hasse_from_C(Cf), rho)[0])
        flrw_tr.append(float(np.mean(trs)))

    slope_flrw, _ = np.polyfit(flrw_R_avg, flrw_tr, 1)
    r_flrw = float(np.corrcoef(flrw_R_avg, flrw_tr)[0, 1])

    print(f"\n3. Summary (T={T}, rho={rho:.1f}):")
    print(f"  Spin-2 [+] vs <R>: r = {r_p:+.4f} | Spin-2 [x] vs <R>: r = {r_x:+.4f} | Helicity-2 isotropy: r = {r_iso:+.4f}")
    print(f"  FLRW slope = {slope_flrw:+.4f} (r = {r_flrw:+.4f}) | Spin-2 slope = {slope_spin2:+.4f}")
    print(f"  Ratio Spin-2 / FLRW = {slope_spin2 / slope_flrw:+.4f} (analytical GHY factor = +0.5000)")
    print(f"Done in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
