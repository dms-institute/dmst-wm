#!/usr/bin/env python3
"""
Wall 2B: Testing the Two Physical Mechanisms for the DESI DR2 alpha_EP <= 0.015 Bound:
  1. Softly-broken SUSY / Pauli-sum-rule cancellation on the EXACT same Hasse resolvent:
     Delta_Gamma(L; m_B, m_F) = Tr(W_SJ(L; m_B)) - Tr(W_SJ(L; m_F))
     Tests whether sharing the exact Hasse resolvent operator crushes Poisson fluctuations
     sigma(Delta_Gamma) while preserving nonzero induced gravity d(Delta_Gamma)/dR!
  2. Continuum-density scaling & RG coarse-graining of alpha_EP(rho):
     Measures alpha_EP = sigma(Tr W_SJ)*sqrt(V4) / (2 * |dTr W_SJ / dR|) across
     increasing causal-set density rho (N = 150, 260, 420 at fixed V4) to test whether
     alpha_EP decouples naturally in the continuum limit rho -> infinity (or stays O(1))!
"""
import time
import numpy as np
from chiral_bf_cancellation import build_3d_torus_causal_set


def sj_trace_mass(L, rho, m):
    N = L.shape[0]
    a4 = np.sqrt(rho) / (2.0 * np.pi * np.sqrt(6.0))
    b4 = -(m * m) / rho
    I = np.eye(N)
    G_R = a4 * (L @ np.linalg.solve(I - (b4 * a4) * L, I))
    Delta = G_R - G_R.T
    ev = np.linalg.eigvalsh(1j * Delta)
    return float(np.sum(ev[ev > 1e-12]))


def main():
    t0 = time.time()
    print("=" * 86)
    print("WALL 2B: SOFT-SUSY MASS-SPLIT CANCELLATION & CONTINUUM-DENSITY SCALING OF alpha_EP")
    print("=" * 86)

    Lbox, T = 1.0, 0.22
    V4 = (2.0 * T) * (Lbox ** 3)

    # ------------------------------------------------------------------
    # TEST 1: Softly-broken SUSY / Pauli-sum-rule on the EXACT same Hasse resolvent
    # ------------------------------------------------------------------
    N = 260
    rho = N / V4
    n_seeds = 24
    print(f"\n--- 1. Soft-SUSY Mass-Split Cancellation on Exact Same Hasse Resolvent (N={N}, rho={rho:.1f}, {n_seeds} seeds) ---")
    print("  Delta_Gamma(L) = Tr(W_SJ(L; m_B)) - Tr(W_SJ(L; m_F))")

    # Precompute causal sets for flat (24 seeds) and FLRW R0 = +/- 3.0 (16 seeds)
    flat_Ls = [build_3d_torus_causal_set(N, Lbox, T, seed=9000 + s, R0=0.0)[1] for s in range(n_seeds)]
    flrw_m_Ls, flrw_p_Ls = [], []
    R_m, R_p = 0.0, 0.0
    for s in range(16):
        _, Lm, _, _, R_m = build_3d_torus_causal_set(N, Lbox, T, seed=9500 + s, R0=-3.0)
        _, Lp, _, _, R_p = build_3d_torus_causal_set(N, Lbox, T, seed=9500 + s, R0=+3.0)
        flrw_m_Ls.append(Lm); flrw_p_Ls.append(Lp)

    # Compute baseline m_B = 1.0
    tr_flat_1 = np.array([sj_trace_mass(L, rho, 1.0) for L in flat_Ls])
    tr_m_1 = np.mean([sj_trace_mass(L, rho, 1.0) for L in flrw_m_Ls])
    tr_p_1 = np.mean([sj_trace_mass(L, rho, 1.0) for L in flrw_p_Ls])
    slope_1 = (tr_p_1 - tr_m_1) / (R_p - R_m)
    alpha_1 = float(np.std(tr_flat_1, ddof=1)) * np.sqrt(V4) / (2.0 * abs(slope_1))
    print(f"  Uncancelled single field (m=1.0): mean={np.mean(tr_flat_1):.2f}, sigma={np.std(tr_flat_1,ddof=1):.3f}, "
          f"dG/dR={slope_1:+.4f}, alpha_EP={alpha_1:.4f}\n")

    print(f"  {'(m_B, m_F)':>12s} | {'Corr(B,F)':>10s} | {'sigma(dG)':>10s} | {'suppression':>11s} | {'d(dG)/dR':>10s} | {'alpha_EP^eff':>12s}")
    print("  " + "-" * 78)
    for mF in [1.05, 1.25, 2.0, 4.0]:
        tr_flat_2 = np.array([sj_trace_mass(L, rho, mF) for L in flat_Ls])
        dg_flat = tr_flat_1 - tr_flat_2
        corr_bf = float(np.corrcoef(tr_flat_1, tr_flat_2)[0, 1])
        sig_dg = float(np.std(dg_flat, ddof=1))
        sup = float(np.std(tr_flat_1, ddof=1)) / sig_dg

        tr_m_2 = np.mean([sj_trace_mass(L, rho, mF) for L in flrw_m_Ls])
        tr_p_2 = np.mean([sj_trace_mass(L, rho, mF) for L in flrw_p_Ls])
        slope_dg = ((tr_p_1 - tr_p_2) - (tr_m_1 - tr_m_2)) / (R_p - R_m)
        alpha_dg = sig_dg * np.sqrt(V4) / (2.0 * abs(slope_dg)) if abs(slope_dg) > 1e-12 else np.inf
        print(f"  (1.00, {mF:4.2f}) | {corr_bf:+10.6f} | {sig_dg:10.5f} | {sup:10.1f}x | {slope_dg:+10.5f} | {alpha_dg:12.4f}")

    # ------------------------------------------------------------------
    # TEST 2: Continuum-Density Scaling of alpha_EP(rho) as rho -> infinity!
    # ------------------------------------------------------------------
    print(f"\n--- 2. Continuum-Density Scaling of alpha_EP(rho) at Fixed V4={V4:.2f} (m=1.0, 16 seeds) ---")
    print(f"  {'N':>5s} | {'rho':>7s} | {'sigma(Tr W)':>11s} | {'dTr(W)/dR':>10s} | {'alpha_EP(rho)':>13s}")
    print("  " + "-" * 58)
    rhos, alphas = [], []
    for N_d in [140, 240, 380]:
        rho_d = N_d / V4
        tf = np.array([sj_trace_mass(build_3d_torus_causal_set(N_d, Lbox, T, seed=8000 + s, R0=0.0)[1], rho_d, 1.0) for s in range(16)])
        tm = np.mean([sj_trace_mass(build_3d_torus_causal_set(N_d, Lbox, T, seed=8500 + s, R0=-3.0)[1], rho_d, 1.0) for s in range(16)])
        tp = np.mean([sj_trace_mass(build_3d_torus_causal_set(N_d, Lbox, T, seed=8500 + s, R0=+3.0)[1], rho_d, 1.0) for s in range(16)])
        sl = (tp - tm) / (R_p - R_m)
        sig = float(np.std(tf, ddof=1))
        a_ep = sig * np.sqrt(V4) / (2.0 * abs(sl))
        rhos.append(rho_d); alphas.append(a_ep)
        print(f"  {N_d:5d} | {rho_d:7.1f} | {sig:11.3f} | {sl:+10.4f} | {a_ep:13.4f}")

    p_exp, _ = np.polyfit(np.log(rhos), np.log(alphas), 1)
    print(f"\n  Power-law scaling alpha_EP(rho) ~ rho^({p_exp:+.3f})  (negative => decouples as rho -> M_Pl^4!)")
    print(f"Done in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
