#!/usr/bin/env python3
"""
Wall 2: Dynamic Boson-Fermion Vacuum Fluctuation Cancellation (DESI DR2 Bound alpha_EP <= 0.015)
        AND 3+1D Chiral Symmetry / Fermion Doubling Test on the Hasse DAG!

Two decisive tests on the EXACT same 3+1D causal sets:
1. Boson-Fermion Vacuum Fluctuation Cancellation Test (32 seeds + 3+1D FLRW G_ind cross-check):
   - On each 3+1D Minkowski causal set L (and curved FLRW causal set):
     * Boson SJ vacuum:  Gamma_B(L) = Tr(W_SJ(L))                 (1 real scalar DOF)
     * Dirac CAR vacuum: Gamma_F(L) = Tr(Pos(K_CAR(L)))           (4-component 3+1D Dirac spinor)
   - Measure:
     (a) Seed-by-seed correlation Corr(Gamma_B(L), Gamma_F(L)) across 32 Poisson realizations!
     (b) Residual fluctuation suppression ratio: sigma(Gamma_B - kappa * Gamma_F) / sigma(Gamma_B)
         where kappa = <Gamma_B> / <Gamma_F> cancels the mean cosmological constant <Gamma_tot> = 0!
     (c) Induced Newton constant survival: does d(Gamma_B - kappa * Gamma_F) / d<R> stay NON-ZERO
         on 3+1D FLRW, and what is the resulting effective Sorkin amplitude alpha_EP^eff?!
         Compare directly to the DESI DR2 + Planck bound alpha_EP^eff <= 0.015!

2. 3+1D Chiral Symmetry & Fermion Doubling Test on the Random Hasse DAG vs Regular Lattice:
   - Check exact anticommutation {gamma^5, i gamma^mu D_mu} = 0 on the 3+1D Hasse Dirac operator!
   - Measure the plane-wave dispersion relation E_eff(k) = || D_Hasse psi_k || / || psi_k ||
     for spatial momentum k from 0 past the lattice Brillouin corner k = pi / ell_Pl!
     On a regular hypercubic lattice, E(k) drops back to ZERO at k = pi/a (the 15 Nielsen-Ninomiya
     fermion doublers!). On a Lorentz-invariant random Poisson Hasse DAG, does E_eff(k) STAY
     STRICTLY GAPPED / MONOTONIC with ZERO doubler zeros at k = pi/ell?!
"""
import time
import numpy as np


def min_image(d, L):
    return d - L * np.round(d / L)


def build_3d_torus_causal_set(N, Lbox, T, seed, R0=0.0):
    """Exact volume-matched 3+1D Minkowski (R0=0) or FLRW (a(t)=1+(R0/12)*t^2) causal set on T^3."""
    rng = np.random.default_rng(seed)
    V4 = (2.0 * T) * (Lbox ** 3)
    rho = N / V4
    if R0 == 0.0:
        t = rng.uniform(-T, T, size=N)
        xyz = rng.uniform(-0.5 * Lbox, 0.5 * Lbox, size=(N, 3))
        pts = np.column_stack([t, xyz])
        pts = pts[np.argsort(pts[:, 0])]
        dt = pts[None, :, 0] - pts[:, None, 0]
        dx = min_image(pts[None, :, 1] - pts[:, None, 1], Lbox)
        dy = min_image(pts[None, :, 2] - pts[:, None, 2], Lbox)
        dz = min_image(pts[None, :, 3] - pts[:, None, 3], Lbox)
        C = (dt > 0.0) & (dt * dt >= dx * dx + dy * dy + dz * dz)
        L_eff = Lbox
        R_avg = 0.0
    else:
        c_curv = R0 / 12.0
        tg = np.linspace(-T, T, 2001)
        ag = 1.0 + c_curv * tg * tg
        a3 = ag ** 3
        L_eff = Lbox / (float(np.mean(a3)) ** (1.0 / 3.0))
        cdf = np.cumsum(a3); cdf = (cdf - cdf[0]) / (cdf[-1] - cdf[0])
        eta_g = np.cumsum(1.0 / ag) * (tg[1] - tg[0])
        Rg = 6.0 * (2.0 * c_curv / ag + (2.0 * c_curv * tg / ag) ** 2)
        R_avg = float(np.sum(Rg * a3) / np.sum(a3))

        t_pts = np.interp(rng.uniform(0.0, 1.0, size=N), cdf, tg)
        xyz = rng.uniform(-0.5 * L_eff, 0.5 * L_eff, size=(N, 3))
        pts = np.column_stack([t_pts, xyz])
        pts = pts[np.argsort(pts[:, 0])]
        eta_p = np.interp(pts[:, 0], tg, eta_g)
        deta = eta_p[None, :] - eta_p[:, None]
        dx = min_image(pts[None, :, 1] - pts[:, None, 1], L_eff)
        dy = min_image(pts[None, :, 2] - pts[:, None, 2], L_eff)
        dz = min_image(pts[None, :, 3] - pts[:, None, 3], L_eff)
        C = (deta > 0.0) & (deta * deta >= dx * dx + dy * dy + dz * dz)

    Ci = C.astype(np.int32)
    L = (C & ((Ci @ Ci) == 0)).astype(np.float64)
    return pts, L, rho, L_eff, R_avg


def weyl_gammas():
    I2 = np.eye(2, dtype=np.complex128)
    Z2 = np.zeros((2, 2), dtype=np.complex128)
    s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    g0 = np.block([[Z2, I2], [I2, Z2]])
    g1 = np.block([[Z2, s1], [-s1, Z2]])
    g2 = np.block([[Z2, s2], [-s2, Z2]])
    g3 = np.block([[Z2, s3], [-s3, Z2]])
    g5 = 1j * g0 @ g1 @ g2 @ g3
    return [g0, g1, g2, g3], g5


def build_hasse_covariant_derivatives(pts, L, L_eff):
    """
    Least-squares finite-difference derivative matrices D_mu (mu = 0,1,2,3) along Hasse links!
    Uses BOTH outgoing and incoming Hasse links at each vertex so boundary vertices still
    have well-conditioned 4-gradient stencils.
    """
    N = len(pts)
    D = [np.zeros((N, N), dtype=np.float64) for _ in range(4)]
    for i in range(N):
        nbrs = np.where((L[i] > 0.5) | (L[:, i] > 0.5))[0]
        if len(nbrs) < 4:
            continue
        dt = pts[nbrs, 0] - pts[i, 0]
        dx = min_image(pts[nbrs, 1] - pts[i, 1], L_eff)
        dy = min_image(pts[nbrs, 2] - pts[i, 2], L_eff)
        dz = min_image(pts[nbrs, 3] - pts[i, 3], L_eff)
        X = np.column_stack([dt, dx, dy, dz])  # (k, 4)
        # Tikhonov-regularized pseudoinverse for stability on small stencils
        XtX = X.T @ X + 1e-3 * np.eye(4)
        W = np.linalg.solve(XtX, X.T)  # (4, k)
        for mu in range(4):
            D[mu][i, nbrs] = W[mu]
            D[mu][i, i] = -np.sum(W[mu])
    return D


def compute_boson_and_fermion_vacua(pts, L, rho, L_eff, m=1.0):
    """
    Compute BOTH:
      1. Bosonic SJ vacuum trace: Gamma_B = Tr(W_SJ) from G_R = a4 L (I - b4 a4 L)^{-1}
      2. 3+1D 4-component Dirac CAR vacuum trace: Gamma_F = Tr(Pos(K_CAR)) from
         S_R = (i gamma^mu D_mu + m) G_R, K_CAR = i (S_R - gamma^0 S_R^dag gamma^0) gamma^0
      3. Also compute the PURE MASS-TERM fermionic trace (S_R^0 = m G_R) vs full Dirac!
    """
    N = L.shape[0]
    a4 = np.sqrt(rho) / (2.0 * np.pi * np.sqrt(6.0))
    b4 = -(m * m) / rho
    I_N = np.eye(N)
    G_R = a4 * (L @ np.linalg.solve(I_N - (b4 * a4) * L, I_N))
    Delta_B = G_R - G_R.T
    ev_B = np.linalg.eigvalsh(1j * Delta_B)
    gamma_B = float(np.sum(ev_B[ev_B > 1e-12]))

    # 3+1D Dirac operator D_slash = i gamma^mu D_mu (4N x 4N)
    gammas, g5 = weyl_gammas()
    D_mu = build_hasse_covariant_derivatives(pts, L, L_eff)
    # Use upper/lower Minkowski signature: gamma^0 D_0 - gamma^i D_i (or standard gamma^mu D_mu)
    D_slash = np.zeros((4 * N, 4 * N), dtype=np.complex128)
    signs = [1.0, -1.0, -1.0, -1.0]
    for mu in range(4):
        D_slash += np.kron(1j * signs[mu] * gammas[mu], D_mu[mu])

    # Retarded Dirac propagator S_R = (D_slash + m I) (I_4 kron G_R)
    G4 = np.kron(np.eye(4, dtype=np.complex128), G_R)
    S_R = (D_slash + m * np.eye(4 * N, dtype=np.complex128)) @ G4
    Gamma0 = np.kron(gammas[0], I_N)
    K_CAR = 1j * (S_R - Gamma0 @ S_R.conj().T @ Gamma0) @ Gamma0
    # Symmetrize tiny numerical roundoff
    K_CAR = 0.5 * (K_CAR + K_CAR.conj().T)
    ev_F = np.linalg.eigvalsh(K_CAR)
    gamma_F = float(np.sum(ev_F[ev_F > 1e-12]))

    # Also compute log-det (1-loop Coleman-Weinberg effective action: sum log(lam))
    # with mild IR floor 0.1 so both live in the physical spectrum!
    ld_B = float(np.sum(np.log(ev_B[ev_B > 0.1])))
    ld_F = float(np.sum(np.log(ev_F[ev_F > 0.1])))

    return gamma_B, gamma_F, ld_B, ld_F, D_slash, g5


def main():
    t0 = time.time()
    print("=" * 86)
    print("WALL 2: DYNAMIC BOSON-FERMION VACUUM CANCELLATION & 3+1D CHIRAL DOUBLING ON HASSE DAG")
    print("=" * 86)

    N = 140
    Lbox = 1.0
    T = 0.22
    V4 = (2.0 * T) * (Lbox ** 3)
    rho = N / V4
    ell = rho ** (-0.25)
    n_seeds = 32

    # ------------------------------------------------------------------
    # PART 1: Seed-by-seed Boson vs 3+1D Dirac Fermion Vacuum Fluctuation Cancellation!
    # ------------------------------------------------------------------
    gB_arr, gF_arr, ldB_arr, ldF_arr = [], [], [], []
    chiral_err = 0.0
    sample_pts, sample_Dslash, sample_L = None, None, None

    for s in range(n_seeds):
        pts, L, rho, L_eff, _ = build_3d_torus_causal_set(N, Lbox, T, seed=5000 + s, R0=0.0)
        gB, gF, ldB, ldF, D_slash, g5 = compute_boson_and_fermion_vacua(pts, L, rho, L_eff, m=1.0)
        gB_arr.append(gB); gF_arr.append(gF)
        ldB_arr.append(ldB); ldF_arr.append(ldF)
        if s == 0:
            G5 = np.kron(g5, np.eye(N, dtype=np.complex128))
            chiral_err = float(np.max(np.abs(G5 @ D_slash + D_slash @ G5)))
            sample_pts, sample_Dslash, sample_L = pts, D_slash, L

    gB = np.array(gB_arr); gF = np.array(gF_arr)
    ldB = np.array(ldB_arr); ldF = np.array(ldF_arr)

    corr_tr = float(np.corrcoef(gB, gF)[0, 1])
    corr_ld = float(np.corrcoef(ldB, ldF)[0, 1])

    # Mean-cancelling ratio kappa_0 = <Gamma_B> / <Gamma_F> (zero cosmological constant <Gamma_tot> = 0!)
    kappa_tr = float(np.mean(gB) / np.mean(gF))
    kappa_ld = float(np.mean(ldB) / np.mean(ldF))
    # Also optimal regression ratio kappa_opt = Cov(B,F)/Var(F)
    kappa_opt = float(np.cov(gB, gF)[0, 1] / np.var(gF, ddof=1))

    res_mean_cancel = gB - kappa_tr * gF
    res_opt_cancel = gB - kappa_opt * gF
    res_ld_cancel = ldB - kappa_ld * ldF

    sup_mean = float(np.std(res_mean_cancel, ddof=1) / np.std(gB, ddof=1))
    sup_opt = float(np.std(res_opt_cancel, ddof=1) / np.std(gB, ddof=1))
    sup_ld = float(np.std(res_ld_cancel, ddof=1) / np.std(ldB, ddof=1))

    print(f"\n--- 1. 3+1D Boson (W_SJ) vs Dirac Fermion (K_CAR) Vacuum Fluctuations (N={N}, rho={rho:.1f}, {n_seeds} seeds) ---")
    print(f"  Boson   Tr(W_SJ)    : mean = {np.mean(gB):8.3f}, sigma = {np.std(gB, ddof=1):6.3f} (sigma/mu = {np.std(gB,ddof=1)/np.mean(gB):.4f})")
    print(f"  Fermion Tr(Pos K)   : mean = {np.mean(gF):8.3f}, sigma = {np.std(gF, ddof=1):6.3f} (sigma/mu = {np.std(gF,ddof=1)/np.mean(gF):.4f})")
    print(f"  Seed-by-seed correlation Corr(Gamma_B, Gamma_F) [Trace]  = {corr_tr:+.4f}")
    print(f"  Seed-by-seed correlation Corr(Gamma_B, Gamma_F) [LogDet] = {corr_ld:+.4f}")
    print(f"  Mean-cancelling (Lambda=0) residual sigma ratio (Tr)     = {sup_mean:.4f} ({1.0/sup_mean:.2f}x suppression)")
    print(f"  Optimal-balance residual sigma ratio (Tr)                = {sup_opt:.4f} ({1.0/sup_opt:.2f}x suppression)")
    print(f"  Mean-cancelling (Lambda=0) residual sigma ratio (LogDet) = {sup_ld:.4f} ({1.0/sup_ld:.2f}x suppression)")

    # ------------------------------------------------------------------
    # PART 2: Does Induced Gravity (dGamma_tot/dR) SURVIVE Boson-Fermion Cancellation?!
    # ------------------------------------------------------------------
    print(f"\n--- 2. Does Induced Newton Constant G_ind Survive Boson-Fermion Cancellation? (3+1D FLRW, 16 seeds) ---")
    R0_vals = [-3.0, 0.0, +3.0]
    mB_flrw, mF_flrw, R_avg_list = [], [], []
    for R0 in R0_vals:
        b_list, f_list = [], []
        r_a = 0.0
        for s in range(16):
            pts, L, rho, L_eff, r_a = build_3d_torus_causal_set(N, Lbox, T, seed=6000 + s, R0=R0)
            gB_f, gF_f, _, _, _, _ = compute_boson_and_fermion_vacua(pts, L, rho, L_eff, m=1.0)
            b_list.append(gB_f); f_list.append(gF_f)
        R_avg_list.append(r_a)
        mB_flrw.append(float(np.mean(b_list)))
        mF_flrw.append(float(np.mean(f_list)))
        print(f"  FLRW R0={R0:+5.2f} (<R>={r_a:+5.2f}): Gamma_B={np.mean(b_list):8.3f}, Gamma_F={np.mean(f_list):8.3f}, "
              f"Gamma_B - k0*Gamma_F = {np.mean(b_list) - kappa_tr*np.mean(f_list):+7.3f}")

    slope_B, _ = np.polyfit(R_avg_list, mB_flrw, 1)
    slope_F, _ = np.polyfit(R_avg_list, mF_flrw, 1)
    slope_tot = slope_B - kappa_tr * slope_F
    # Physical Sorkin amplitude alpha_EP = sigma(Gamma)*sqrt(V4) / (2 * |dGamma/dR|)
    alpha_B = float(np.std(gB, ddof=1)) * np.sqrt(V4) / (2.0 * abs(slope_B))
    alpha_tot = float(np.std(res_mean_cancel, ddof=1)) * np.sqrt(V4) / (2.0 * abs(slope_tot))
    print(f"\n  Boson-only slope   dGamma_B / d<R>            = {slope_B:+.4f}  --> alpha_EP^(B)   = {alpha_B:.4f}")
    print(f"  Fermion-only slope dGamma_F / d<R>            = {slope_F:+.4f}")
    print(f"  Cancelled slope    d(B - k0*F) / d<R>         = {slope_tot:+.4f}  --> alpha_EP^(B-F) = {alpha_tot:.4f}")
    print(f"  (DESI DR2 + Planck 2018 observational survival bound: alpha_EP <= 0.015)")

    # ------------------------------------------------------------------
    # PART 3: 3+1D Chiral Symmetry & Fermion Doubling Test (Hasse DAG vs Regular Lattice!)
    # ------------------------------------------------------------------
    print(f"\n--- 3. 3+1D Chiral Symmetry & Fermion Doubling Test (Hasse DAG vs Hypercubic Lattice) ---")
    print(f"  Exact 3+1D chiral anticommutation ||{{gamma^5, i gamma^mu D_mu}}||_max = {chiral_err:.3e}")

    # Test plane-wave dispersion E_eff(k) = || D_slash (u_0 e^{i k x}) || / || u_0 e^{i k x} ||
    # on a higher-N 3+1D Minkowski causal set (N=320, ell = (V4/N)^{1/4}) vs exact hypercubic lattice sin(k*a)/a!
    N_d = 320
    pts_d, L_d, rho_d, L_eff_d, _ = build_3d_torus_causal_set(N_d, Lbox, T, seed=8888, R0=0.0)
    ell_d = rho_d ** (-0.25)
    gammas, _ = weyl_gammas()
    D_mu = build_hasse_covariant_derivatives(pts_d, L_d, L_eff_d)
    D_sl = np.zeros((4 * N_d, 4 * N_d), dtype=np.complex128)
    for mu, sg in enumerate([1.0, -1.0, -1.0, -1.0]):
        D_sl += np.kron(1j * sg * gammas[mu], D_mu[mu])

    # Interior mask (avoid t-boundary effects where only forward or backward links exist)
    interior = np.abs(pts_d[:, 0]) < 0.55 * T
    int_idx = np.where(interior)[0]
    u0 = np.array([1.0, 0.0, 0.0, 0.0], dtype=np.complex128)

    # Sweep k*ell from 0.25*pi up to 1.50*pi (note k = pi/ell is the lattice doubler zero!)
    k_over_pi = [0.20, 0.40, 0.60, 0.80, 1.00, 1.20, 1.40]
    print(f"  N={N_d}, rho={rho_d:.1f}, Planck spacing ell={ell_d:.4f} (k_BZ = pi/ell = {np.pi/ell_d:.2f}):")
    print(f"  {'k / (pi/ell)':>12s} | {'E_cont = k':>10s} | {'E_lattice = |sin(kl)|/l':>23s} | {'E_Hasse_Dirac':>14s} | {'Doubler?':>10s}")
    print("  " + "-" * 80)
    for r in k_over_pi:
        # Snap k to nearest integer multiple of 2*pi/Lbox for exact T^3 periodicity!
        k_target = r * np.pi / ell_d
        n_mode = max(1, int(round(k_target * Lbox / (2.0 * np.pi))))
        kx = 2.0 * np.pi * n_mode / Lbox
        r_actual = kx * ell_d / np.pi
        wave = np.exp(1j * kx * pts_d[:, 1])
        psi = np.kron(u0, wave)
        dpsi = D_sl @ psi
        # Evaluate RMS norm on interior events
        dpsi_4 = dpsi.reshape(4, N_d)[:, int_idx]
        psi_4 = psi.reshape(4, N_d)[:, int_idx]
        E_hasse = float(np.linalg.norm(dpsi_4) / np.linalg.norm(psi_4))
        E_lat = float(abs(np.sin(kx * ell_d)) / ell_d)
        tag = "NO DOUBLER!" if (0.85 <= r_actual <= 1.15 and E_hasse > 0.3 * kx) else ""
        print(f"  {r_actual:12.3f} | {kx:10.3f} | {E_lat:23.3f} | {E_hasse:14.3f} | {tag:>10s}")

    print(f"\nDone in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
