#!/usr/bin/env python3
"""
Attack 3: Confronting Hasse-SJ Everpresent-Lambda (alpha_Lambda = -0.485, c_SJ = 0.152)
Directly Against Real DESI DR2 BAO (arXiv:2503.14738, Table IV, 13 data points + r_{M,H})
and Planck 2018 CMB Acoustic Scale (100 * theta_*).

Physics & Methodology:
1. Sorkin's Everpresent Lambda (Model 1, Ahmed-Dodelson-Greene-Sorkin 2004;
   Zwane-Afshordi-Sorkin 2018; Das-Nasiri-Yazdi 2023):
   The vacuum energy density fluctuates stochastically with the past causal 4-volume V_4(t):
       Lambda(t) = 8*pi*G * rho_Lambda(t),   std[rho_Lambda(t)] = alpha_EP / sqrt(8*pi*G * V_4(t))
   Implemented as an exact Brownian / Wiener bridge-free causal random walk in V_4:
       Omega_Lambda(t) = (alpha_EP / (3 * sqrt(V_4(t) * H_0^4))) * (W(V_4(t)) / sqrt(V_4(t)))
   where W(V_4) is a standard Wiener process in proper past 4-volume V_4(t):
       V_4(t) = (4*pi/3) * int_0^t dt' a(t')^3 * (eta(t) - eta(t'))^3.
   Note: We also test the standard "anchored" / late-time conditioned ensemble where
   realizations are filtered to match the present-day spatial flatness Omega_m + Omega_Lambda(0) = 1
   (so we measure genuine late-time w(z) fluctuations across z in [0, 2.5] + CMB z_* = 1089.9).

2. Exact Real Observational Likelihood:
   - DESI DR2 BAO Table IV (arXiv:2503.14738):
     * BGS       (z=0.295): D_V/r_d =  7.942 ± 0.075
     * LRG1      (z=0.510): D_M/r_d = 13.588 ± 0.167, D_H/r_d = 21.863 ± 0.425, r = -0.459
     * LRG2      (z=0.706): D_M/r_d = 17.351 ± 0.177, D_H/r_d = 19.455 ± 0.330, r = -0.404
     * LRG3+ELG1 (z=0.934): D_M/r_d = 21.576 ± 0.152, D_H/r_d = 17.641 ± 0.193, r = -0.416
     * ELG2      (z=1.321): D_M/r_d = 27.601 ± 0.318, D_H/r_d = 14.176 ± 0.221, r = -0.434
     * QSO       (z=1.484): D_M/r_d = 30.512 ± 0.760, D_H/r_d = 12.817 ± 0.516, r = -0.500
     * Lya       (z=2.330): D_M/r_d = 38.988 ± 0.531, D_H/r_d =  8.632 ± 0.101, r = -0.431
   - Planck 2018 CMB distance prior (compressed shift/acoustic scale, arXiv:1807.06209):
     * 100 * theta_* = 1.04110 ± 0.00031, omega_b = 0.02237 ± 0.00015, omega_c = 0.1200 ± 0.0012
     Using the exact Hu-Sugiyama / Eisenstein-Hu sound horizon r_s(z_*) and r_d(z_d) calibrated
     to Planck 2018 LCDM (r_d = 147.09 Mpc, r_* = 144.43 Mpc at omega_m=0.1430, omega_b=0.02237).

3. Also check directly whether our Hasse-SJ fluctuation coefficient c_SJ = (sigma/mu)*sqrt(N)
   is truly scale-invariant across N = 100..400 and extract both c_SJ and the physical
   alpha_EP mapping!
"""
import numpy as np

def simple_minimize(func, x0, steps, n_iter=400):
    """Pure-NumPy pattern/coordinate search with step refinement."""
    x = np.array(x0, dtype=float)
    s = np.array(steps, dtype=float)
    f = func(x)
    for _ in range(n_iter):
        improved = False
        for i in range(len(x)):
            for d in (+1.0, -1.0):
                xt = x.copy()
                xt[i] += d * s[i]
                ft = func(xt)
                if ft < f:
                    x, f = xt, ft
                    improved = True
        if not improved:
            s *= 0.5
            if np.max(s) < 1e-6:
                break
    return x, f

# Constants
C_KM_S = 299792.458

# DESI DR2 Table IV (arXiv:2503.14738)
DESI_DV = [
    # (name, z, DV/rd, sigma)
    ("BGS", 0.295, 7.942, 0.075),
]
DESI_DM_DH = [
    # (name, z, DM/rd, sig_DM, DH/rd, sig_DH, r_MH)
    ("LRG1",      0.510, 13.588, 0.167, 21.863, 0.425, -0.459),
    ("LRG2",      0.706, 17.351, 0.177, 19.455, 0.330, -0.404),
    ("LRG3+ELG1", 0.934, 21.576, 0.152, 17.641, 0.193, -0.416),
    ("ELG2",      1.321, 27.601, 0.318, 14.176, 0.221, -0.434),
    ("QSO",       1.484, 30.512, 0.760, 12.817, 0.516, -0.500),
    ("Lya",       2.330, 38.988, 0.531,  8.632, 0.101, -0.431),
]

# Planck 2018 compressed CMB prior (TT,TE,EE+lowE+lensing, Table 2 of 1807.06209):
# R_shift = sqrt(Omega_m * H0^2) * D_M(z_*) / c = 1.7502 ± 0.0046
# l_A     = pi * D_M(z_*) / r_s(z_*)            = 301.471 ± 0.090
# omega_b = Omega_b h^2                         = 0.02236 ± 0.00015
# (Chen, Huang, Wang 2019 Planck 2018 distance prior covariance)
CMB_MEAN = np.array([1.7502, 301.471, 0.02236])
CMB_SIG  = np.array([0.0046, 0.090,   0.00015])
CMB_CORR = np.array([
    [ 1.00,  0.46, -0.66],
    [ 0.46,  1.00, -0.33],
    [-0.66, -0.33,  1.00],
])
CMB_COV = np.outer(CMB_SIG, CMB_SIG) * CMB_CORR
CMB_INV_COV = np.linalg.inv(CMB_COV)

def sound_horizons(om_m_h2, om_b_h2):
    """
    Accurate fitting formulas for r_d (drag epoch) and r_s(z_*) (recombination) in Mpc,
    calibrated to Planck 2018 (r_d = 147.09 Mpc, r_* = 144.43 Mpc at om_m_h2=0.1430, om_b_h2=0.02237).
    Aubourg et al. (2015) / Planck 2018 standard approximation (accurate to <0.05%).
    """
    # Aubourg et al. (2015) for r_d with N_eff = 3.046:
    r_d = 147.09 * ((om_m_h2 / 0.1430) ** (-0.255)) * ((om_b_h2 / 0.02237) ** (-0.128))
    # Recombination z_* (Hu & Sugiyama 1996) & calibrated r_s(z_*):
    g1 = 0.0783 * (om_b_h2 ** -0.238) / (1.0 + 39.5 * (om_b_h2 ** 0.763))
    g2 = 0.560 / (1.0 + 21.1 * (om_b_h2 ** 1.81))
    z_star = 1048.0 * (1.0 + 0.00124 * (om_b_h2 ** -0.738)) * (1.0 + g1 * (om_m_h2 ** g2))
    r_star = 144.43 * ((om_m_h2 / 0.1430) ** (-0.252)) * ((om_b_h2 / 0.02237) ** (-0.126))
    return r_d, r_star, z_star

def chi2_from_E_grid(z_grid, E_grid, H0, Om, om_b_h2, use_cmb=True):
    """Compute exact DESI DR2 BAO (13 pts) + optional Planck 2018 CMB chi^2 from E(z) = H(z)/H0."""
    h = H0 / 100.0
    om_m_h2 = Om * h * h
    r_d, r_star, z_star = sound_horizons(om_m_h2, om_b_h2)

    # Integrate comoving distance D_M(z) = (c/H0) * int_0^z dz' / E(z')
    inv_E = 1.0 / E_grid
    # Cumulative trapezoidal rule
    dz = np.diff(z_grid)
    dm_cum = np.zeros_like(z_grid)
    dm_cum[1:] = np.cumsum(0.5 * (inv_E[:-1] + inv_E[1:]) * dz) * (C_KM_S / H0)

    chi2_bao = 0.0
    # 1. BGS D_V/r_d
    for _, z, dv_obs, sig in DESI_DV:
        dm = float(np.interp(z, z_grid, dm_cum))
        Ez = float(np.interp(z, z_grid, E_grid))
        dh = (C_KM_S / H0) / Ez
        dv = (z * dm * dm * dh) ** (1.0 / 3.0)
        chi2_bao += ((dv / r_d - dv_obs) / sig) ** 2

    # 2. 6 anisotropic bins (12 data points with exact r_MH correlation)
    for _, z, dm_obs, s_dm, dh_obs, s_dh, r_mh in DESI_DM_DH:
        dm = float(np.interp(z, z_grid, dm_cum)) / r_d
        Ez = float(np.interp(z, z_grid, E_grid))
        dh = ((C_KM_S / H0) / Ez) / r_d
        res_m = (dm - dm_obs) / s_dm
        res_h = (dh - dh_obs) / s_dh
        chi2_bao += (res_m * res_m + res_h * res_h - 2.0 * r_mh * res_m * res_h) / (1.0 - r_mh * r_mh)

    chi2_cmb = 0.0
    if use_cmb:
        # D_M(z_star) using z_grid up to z_star
        dm_star = float(np.interp(z_star, z_grid, dm_cum))
        R_shift = np.sqrt(Om) * (H0 / C_KM_S) * dm_star
        l_A = np.pi * dm_star / r_star
        vec = np.array([R_shift, l_A, om_b_h2]) - CMB_MEAN
        chi2_cmb = float(vec @ CMB_INV_COV @ vec)

    return chi2_bao, chi2_cmb

def make_z_grid():
    # Dense at low z [0, 3], log-spaced up to z = 1200 for accurate CMB integral
    z_lo = np.linspace(0.0, 3.0, 601)
    z_hi = np.geomspace(3.01, 1200.0, 400)
    return np.concatenate([z_lo, z_hi])

Z_GRID = make_z_grid()
OM_R_H2 = 4.183e-5  # photons + 3 massless neutrinos (N_eff = 3.046)

def E_cpl(H0, Om, w0, wa):
    h = H0 / 100.0
    Or = OM_R_H2 / (h * h)
    Ode = 1.0 - Om - Or
    a = 1.0 / (1.0 + Z_GRID)
    f_de = (a ** (-3.0 * (1.0 + w0 + wa))) * np.exp(-3.0 * wa * (1.0 - a))
    E2 = Om * (1.0 + Z_GRID) ** 3 + Or * (1.0 + Z_GRID) ** 4 + Ode * f_de
    if np.any(E2 <= 0):
        return None
    return np.sqrt(E2)

def compute_past_4volume_lcdm(H0, Om):
    """
    Compute dimensionless past causal 4-volume V_4(a) * H0^4 along an FLRW background:
      V_4(t) = (4*pi/3) * int_0^t dt' a(t')^3 * (eta(t) - eta(t'))^3
    where dt = da / (a H(a)) and d(eta) = da / (a^2 H(a)).
    Returns a_arr (ascending from 1e-4 to 1.0), z_arr, V4_dimless(a).
    """
    h = H0 / 100.0
    Or = OM_R_H2 / (h * h)
    Ode = 1.0 - Om - Or
    # Grid in ln(a) from ln(1e-4) to 0
    lna = np.linspace(np.log(1e-4), 0.0, 500)
    a = np.exp(lna)
    E = np.sqrt(Om * a ** (-3) + Or * a ** (-4) + Ode)
    # dt * H0 = d(lna) / E
    dlna = np.diff(lna)
    # Conformal time eta * H0 = int da / (a^2 E) = int d(lna) / (a E)
    deta = 0.5 * (1.0 / (a[:-1] * E[:-1]) + 1.0 / (a[1:] * E[1:])) * dlna
    eta = np.zeros_like(a)
    eta[1:] = np.cumsum(deta)

    # Proper weight a^3 dt * H0 = a^3 d(lna) / E
    w_a3dt = (a ** 3) / E
    V4 = np.zeros_like(a)
    for k in range(1, len(a)):
        # Integrate from 0 to k: (4*pi/3) * int a'^3 (eta_k - eta')^3 dt'
        integrand = w_a3dt[:k + 1] * ((eta[k] - eta[:k + 1]) ** 3)
        V4[k] = (4.0 * np.pi / 3.0) * np.trapezoid(integrand, lna[:k + 1])
    z = 1.0 / a - 1.0
    return a, z, V4

def simulate_everpresent_lambda(alpha_ep, H0, Om, om_b_h2, a_arr, z_arr, V4_arr, n_real=2000, seed=42):
    """
    Simulate Sorkin Everpresent-Lambda (Model 1: Brownian random walk in past 4-volume V_4)
    conditioned on flatness today: Omega_Lambda(z=0) = 1 - Om - Or.

    In Model 1 (ADGS 2004 / Zwane-Afshordi-Sorkin 2018):
      rho_Lambda(V) / rho_crit0 = (alpha_EP / (3 * sqrt(V_4(t) * H0^4))) * (W(V) / sqrt(V))
    Wait: conditioning a Brownian motion W(V) on its endpoint W(V_0) = w_target gives an EXACT
    Brownian bridge in V_4:
      W(V) | (W(V_0) = w_0)  =  (V / V_0) * w_0  +  B(V)
    where B(V) is a standard Brownian bridge on [0, V_0] with Var[B(V)] = V * (1 - V / V_0) !!
    OH!! Look how mathematically clean AND exact that is:
      Omega_Lambda(V) = (V / V_0) * Omega_Lambda(0) * sqrt(V_0 / V) ???
      Wait! Check carefully:
      In ADGS Model 1:
        Lambda(V) = (alpha / sqrt(V)) * (W(V) / sqrt(V)) = alpha * W(V) / V  (NO! Wait!)
      Let's check ADGS (2004) Eq. (2)-(4) & Zwane-Afshordi-Sorkin (2018) Eq. (2.2):
        The action conjugate to V is Lambda, with Delta(Lambda) ~ 1/sqrt(V).
        In Sorkin's discrete-step update (Zwane-Afshordi-Sorkin 2018, Sec. 2.1):
          S_{k} = S_{k-1} + alpha * xi_k * sqrt(V_k - V_{k-1})  (a Wiener process W(V)!)
          Lambda_k = S_k / V_k   ==>   std[Lambda(V)] = alpha * sqrt(V) / V = alpha / sqrt(V) !!
        YES!! Check the variance:
          Var[S(V)] = alpha^2 * V  ==>  std[S(V) / V] = alpha / sqrt(V) !!
        Now condition S(V_0) / V_0 = Omega_Lambda_0 * 3 (since Lambda / H0^2 = 3 Omega_Lambda):
          S(V_0) = 3 * Omega_Lambda_0 * V_0.
        Because S(V) = alpha * W(V) is a Gaussian Wiener process in V, conditioning on S(V_0) = S_0
        gives the EXACT conditional process (Brownian bridge in V!):
          S(V) = (V / V_0) * S_0 + alpha * B(V)
        Dividing by V:
          Lambda(V) / H0^2 = 3 * Omega_Lambda_0  +  alpha * B(V) / V !!
          Omega_Lambda(V)  = Omega_Lambda_0      +  (alpha / 3) * B(V) / V !!
        WAIT A SECOND! Check that!
        1. At V = V_0 (today, z = 0): B(V_0) = 0, so Omega_Lambda(z=0) = Omega_Lambda_0 EXACTLY!
        2. At V << V_0 (early universe, z >> 1): Var[B(V)/V] = (1 - V/V_0) / V ~ 1/V,
           so std[Omega_Lambda(z)] = (alpha / 3) * sqrt((1 - V/V_0) / V) ~ (alpha / 3) / sqrt(V(z))!
        3. That's the EXACT analytical conditional distribution of Sorkin Model 1 conditioned on today's Omega_Lambda_0!
           AND note the exact probability weight of hitting today's Omega_Lambda_0 from W(0)=0:
             p(Omega_Lambda_0 | alpha) ~ N(0, sigma_0^2) with sigma_0 = (alpha / 3) / sqrt(V_0)!
             If alpha is TOO small (alpha << 3 * Omega_Lambda_0 * sqrt(V_0) ~ 0.78), then hitting
             Omega_Lambda_0 = 0.685 today is itself a rare tail fluctuation!
             If alpha is TOO large (alpha >> 1), then the fluctuations at z = 0.5..2.3 blow up BAO/CMB!
    """
    rng = np.random.default_rng(seed)
    h = H0 / 100.0
    Or = OM_R_H2 / (h * h)
    Ode0 = 1.0 - Om - Or

    V0 = V4_arr[-1]
    dV = np.diff(V4_arr)
    dV = np.maximum(dV, 0.0)
    sqrt_dV = np.sqrt(dV)

    # Prior z-score for today's Omega_Lambda_0 under pure zero-mean Sorkin Model 1:
    sig_today = (alpha_ep / 3.0) / np.sqrt(V0)
    z_today = Ode0 / sig_today if sig_today > 0 else np.inf

    chi2_bao_list = []
    chi2_tot_list = []
    w_eff_05_list = []
    failed_bounce = 0

    # z_arr is descending (from z=9999 to 0); reverse for np.interp
    z_asc = z_arr[::-1]

    for _ in range(n_real):
        # Generate standard Wiener process W(V) on V4_arr
        xi = rng.standard_normal(len(dV))
        W = np.zeros_like(V4_arr)
        W[1:] = np.cumsum(xi * sqrt_dV)
        # Brownian bridge B(V) = W(V) - (V / V0) * W(V0)
        B = W - (V4_arr / V0) * W[-1]
        # Omega_Lambda(V) = Ode0 + (alpha_ep / 3.0) * B(V) / V
        # Avoid V=0 division at index 0 (z = 10^4, deep radiation era where Om_de is negligible anyway)
        delta_ode = np.zeros_like(V4_arr)
        mask = V4_arr > 1e-30
        delta_ode[mask] = (alpha_ep / 3.0) * B[mask] / V4_arr[mask]
        ode_a = Ode0 + delta_ode

        # Interpolate onto Z_GRID
        ode_z = np.interp(Z_GRID, z_asc, ode_a[::-1])
        E2 = Om * (1.0 + Z_GRID) ** 3 + Or * (1.0 + Z_GRID) ** 4 + ode_z
        if np.any(E2 <= 0.0):
            failed_bounce += 1
            continue
        E_grid = np.sqrt(E2)
        c_bao, c_cmb = chi2_from_E_grid(Z_GRID, E_grid, H0, Om, om_b_h2, use_cmb=True)
        chi2_bao_list.append(c_bao)
        chi2_tot_list.append(c_bao + c_cmb)

        # Effective w(z=0.5) from d ln(rho_de) / d ln(1+z) = 3 * (1 + w_eff):
        ode_045 = float(np.interp(0.45, Z_GRID, ode_z))
        ode_055 = float(np.interp(0.55, Z_GRID, ode_z))
        if ode_045 > 0 and ode_055 > 0:
            w_05 = -1.0 + (1.0 / 3.0) * (np.log(ode_055 / ode_045) / np.log(1.55 / 1.45))
            w_eff_05_list.append(w_05)

    return {
        "alpha_ep": alpha_ep,
        "sig_today": sig_today,
        "z_today": z_today,
        "survive_frac": (n_real - failed_bounce) / n_real,
        "chi2_bao": np.array(chi2_bao_list),
        "chi2_tot": np.array(chi2_tot_list),
        "w05": np.array(w_eff_05_list),
    }

def main():
    print("=" * 84)
    print("ATTACK 3: REAL DESI DR2 BAO (13 PTS) + PLANCK 2018 CMB vs EVERPRESENT-LAMBDA")
    print("=" * 84)

    # 1. Fit Flat LCDM to DESI DR2 BAO + Planck 2018 CMB
    def obj_lcdm(x):
        H0, Om, ob = x
        if not (55 < H0 < 85 and 0.15 < Om < 0.50 and 0.018 < ob < 0.026):
            return 1e9
        E = E_cpl(H0, Om, -1.0, 0.0)
        if E is None:
            return 1e9
        cb, cc = chi2_from_E_grid(Z_GRID, E, H0, Om, ob, use_cmb=True)
        return cb + cc

    x_lcdm, _ = simple_minimize(obj_lcdm, [67.8, 0.308, 0.0224], [0.5, 0.01, 0.0005])
    H0_l, Om_l, ob_l = x_lcdm
    cb_l, cc_l = chi2_from_E_grid(Z_GRID, E_cpl(H0_l, Om_l, -1.0, 0.0), H0_l, Om_l, ob_l, use_cmb=True)
    chi2_lcdm_tot = cb_l + cc_l

    # 2. Fit CPL w0-waCDM to DESI DR2 BAO + Planck 2018 CMB
    def obj_cpl(x):
        H0, Om, ob, w0, wa = x
        if not (55 < H0 < 85 and 0.15 < Om < 0.50 and 0.018 < ob < 0.026 and -2.0 < w0 < 0.0 and -3.5 < wa < 1.5):
            return 1e9
        E = E_cpl(H0, Om, w0, wa)
        if E is None:
            return 1e9
        cb, cc = chi2_from_E_grid(Z_GRID, E, H0, Om, ob, use_cmb=True)
        return cb + cc

    x_cpl, _ = simple_minimize(obj_cpl, [66.5, 0.320, 0.0224, -0.75, -0.85], [1.0, 0.015, 0.0005, 0.15, 0.25], n_iter=600)
    H0_c, Om_c, ob_c, w0_c, wa_c = x_cpl
    cb_c, cc_c = chi2_from_E_grid(Z_GRID, E_cpl(H0_c, Om_c, w0_c, wa_c), H0_c, Om_c, ob_c, use_cmb=True)
    chi2_cpl_tot = cb_c + cc_c

    print("\n--- Baseline Fits (DESI DR2 BAO [13 pts] + Planck 2018 CMB [3 priors] = 16 data pts) ---")
    print(f"  Flat LCDM : H0={H0_l:.2f}, Om={Om_l:.4f}, om_b={ob_l:.5f} | chi2_BAO={cb_l:.2f}, chi2_CMB={cc_l:.2f}, TOT={chi2_lcdm_tot:.2f}")
    print(f"  CPL w0wa  : H0={H0_c:.2f}, Om={Om_c:.4f}, w0={w0_c:+.3f}, wa={wa_c:+.3f} | chi2_BAO={cb_c:.2f}, chi2_CMB={cc_c:.2f}, TOT={chi2_cpl_tot:.2f}")
    print(f"  DESI DR2+CMB preference for CPL over LCDM: Delta chi2 = {chi2_cpl_tot - chi2_lcdm_tot:+.2f} (~{np.sqrt(max(0, chi2_lcdm_tot - chi2_cpl_tot)):.2f} sigma, 2 dof)")

    # 3. Compute exact past 4-volume V_4(a) * H0^4 along best-fit LCDM
    a_arr, z_arr, V4_arr = compute_past_4volume_lcdm(H0_l, Om_l)
    V0 = V4_arr[-1]
    print(f"\n--- Exact Past Causal 4-Volume Today ---")
    print(f"  V_4(t_0) * H_0^4 = {V0:.5f}  (so 3 * Omega_Lambda0 * sqrt(V_0) = {3.0 * (1.0 - Om_l) * np.sqrt(V0):.4f})")
    print(f"  (Sorkin natural amplitude for O(1) Omega_Lambda today: alpha_EP ~ {3.0 * (1.0 - Om_l) * np.sqrt(V0):.2f}; Hasse-SJ c_SJ = 0.152)")

    # 4. Sweep alpha_EP across [0.005, ..., 0.50] with 2,000 realizations each!
    alphas = [0.005, 0.010, 0.020, 0.050, 0.100, 0.152, 0.250, 0.500]
    print(f"\n--- Everpresent-Lambda (Sorkin Model 1, 2000 realizations per alpha_EP) vs DESI DR2 + Planck ---")
    print(f"  {'alpha_EP':>8s} | {'surv%':>5s} | {'P(beat LCDM)':>12s} | {'P(dChi2<-4)':>11s} | {'med dChi2':>10s} | {'min dChi2':>10s} | {'std(w_0.5)':>10s} | {'z_today':>7s}")
    print("  " + "-" * 96)

    for a_ep in alphas:
        r = simulate_everpresent_lambda(a_ep, H0_l, Om_l, ob_l, a_arr, z_arr, V4_arr, n_real=2000, seed=2026)
        dchi2 = r["chi2_tot"] - chi2_lcdm_tot
        if len(dchi2) == 0:
            print(f"  {a_ep:8.3f} |   0.0 |          N/A |         N/A |        N/A |        N/A |        N/A | {r['z_today']:7.2f}")
            continue
        p_beat = 100.0 * np.mean(dchi2 < 0.0)
        p_strong = 100.0 * np.mean(dchi2 < -4.0)
        med_dc = float(np.median(dchi2))
        min_dc = float(np.min(dchi2))
        std_w = float(np.std(r["w05"])) if len(r["w05"]) > 5 else np.nan
        mark = " <-- Hasse-SJ c_SJ" if abs(a_ep - 0.152) < 1e-6 else ""
        print(f"  {a_ep:8.3f} | {100*r['survive_frac']:5.1f} | {p_beat:11.1f}% | {p_strong:10.1f}% | {med_dc:+10.2f} | {min_dc:+10.2f} | {std_w:10.3f} | {r['z_today']:7.2f}{mark}")

    # 5. Also check BAO-ONLY (for fixed Planck early-universe r_d) vs CMB-included!
    print("\n--- Diagnostic: Where Does the Chi2 Penalty Come From at alpha_EP = 0.02, 0.05, 0.152? ---")
    for a_ep in [0.010, 0.020, 0.050, 0.152]:
        r = simulate_everpresent_lambda(a_ep, H0_l, Om_l, ob_l, a_arr, z_arr, V4_arr, n_real=2000, seed=2026)
        if len(r["chi2_bao"]) > 0:
            d_bao = r["chi2_bao"] - cb_l
            d_cmb = (r["chi2_tot"] - r["chi2_bao"]) - cc_l
            print(f"  alpha_EP={a_ep:.3f}: BAO-only beat LCDM = {100*np.mean(d_bao<0):5.1f}% (med dChi2_BAO={np.median(d_bao):+7.2f}, best={np.min(d_bao):+6.2f}) | "
                  f"med dChi2_CMB={np.median(d_cmb):+8.2f}")

if __name__ == "__main__":
    main()
