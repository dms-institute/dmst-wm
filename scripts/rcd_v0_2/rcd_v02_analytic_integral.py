"""Exact Operator-Trace (Jacobi) Perturbation & Closed-Form Continuum Integral for RCD v0.2.

Decomposes the measured Ricci slope c_R = -(d ln RC_ent / dR)|_{R=0} on the
volume-matched 3+1D T^3 slab (T = 0.70) into:
  1. Closed-form continuum slab integral:
       <tau^2>_slab = (4/21) T^2 = 0.09333...
       c_R^(continuum_ent) = (7 / (60 ln 2)) * <tau^2>_slab / <H_0>
  2. Exact finite-N Jacobi trace of the Gibbons-Solodukhin entropy perturbation:
       delta RC_ent^(ent) = (2 / ln 2) * Tr[(I + K_0^T K_0)^{-1} K_0^T (K_res * delta H_GS)]
  3. Direct numerical finite-difference slope from volume-matched cos/cosh FLRW
     at small R(0) = ±3.84 (w = 0.8), decomposed into:
       - Propagator shift (K_res)
       - Branching-entropy shift (H_spatial)
"""

from __future__ import annotations

import math
import numpy as np

from rcd_causal_sets import hasse_diagram, normalized_dag_adj, transitive_closure
from rcd_v02_ricci_vs_weyl_torus import sample_t_with_weight


def compute_K_parts(P: np.ndarray, L: np.ndarray, z: float = 1.0):
    n = L.shape[0]
    I = np.eye(n)
    C = transitive_closure(L)
    A = normalized_dag_adj(L, mode="sym")
    G = np.linalg.solve(I - z * A, I)
    K_res = G - I - z * A
    K_res[L > 0.5] = 0.0
    np.fill_diagonal(K_res, 0.0)

    depth = np.full((n, n), -1, dtype=np.int16)
    L_bool = L > 0.5
    for i in range(n - 1, -1, -1):
        depth[i, i] = 0
        nbrs = np.flatnonzero(L_bool[i])
        if len(nbrs) > 0:
            sub = depth[nbrs]
            best = np.max(np.where(sub >= 0, sub + 1, -1), axis=0)
            depth[i] = np.maximum(depth[i], best)

    G_strict = G - I
    H_sp = np.zeros_like(K_res)
    for i in range(n):
        js = np.flatnonzero((L[i] < 0.5) & (depth[i] >= 2))
        if len(js) == 0:
            continue
        vs = np.flatnonzero(G_strict[i] > 1e-15)
        if len(vs) == 0:
            continue
        F = G_strict[i, vs][:, None] * G_strict[np.ix_(vs, js)]
        tot = F.sum(axis=0)
        valid = tot > 1e-15
        if not np.any(valid):
            continue
        jv = js[valid]
        Fv = F[:, valid] / tot[valid][None, :]
        with np.errstate(divide="ignore", invalid="ignore"):
            H_int = -np.sum(
                np.where(Fv > 1e-15, Fv * np.log2(np.where(Fv > 1e-15, Fv, 1.0)), 0.0),
                axis=0,
            )
        d_vec = np.maximum(1.0, depth[i, jv].astype(np.float64) - 1.0)
        H_sp[i, jv] = np.maximum(0.0, H_int - np.log2(d_vec))

    K_ent = K_res * H_sp
    ev = np.maximum(np.linalg.eigvalsh(K_ent.T @ K_ent), 0.0)
    rc_ent = float(np.sum(np.log2(1.0 + ev)))
    return K_res, H_sp, K_ent, rc_ent


def flat_torus_and_tau2(n: int, seed: int, t_half: float = 0.35):
    P = sample_t_with_weight(n, t_half, lambda t: 1.0, 1.0, seed)
    t, x, y, z = P[:, 0], P[:, 1], P[:, 2], P[:, 3]
    C = np.zeros((n, n), dtype=np.int8)
    tau2 = np.zeros((n, n), dtype=np.float64)
    for i in range(n - 1):
        dt = t[i + 1 :] - t[i]
        dx = np.minimum(np.abs(x[i + 1 :] - x[i]), 1.0 - np.abs(x[i + 1 :] - x[i]))
        dy = np.minimum(np.abs(y[i + 1 :] - y[i]), 1.0 - np.abs(y[i + 1 :] - y[i]))
        dz = np.minimum(np.abs(z[i + 1 :] - z[i]), 1.0 - np.abs(z[i + 1 :] - z[i]))
        s2 = dt * dt - (dx * dx + dy * dy + dz * dz)
        causal = (dt > 0.0) & (s2 >= 0.0)
        C[i, i + 1 :] = causal.astype(np.int8)
        tau2[i, i + 1 :] = np.where(causal, s2, 0.0)
    return P, hasse_diagram(C), tau2


def vol_matched_flrw_L(n: int, omega: float, sign: int, seed: int, t_half: float = 0.35):
    ts = np.linspace(-t_half, t_half, 1001)
    if sign > 0:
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
        t1, t2 = t[i], t[i + 1 :]
        if sign > 0:
            I_inv = (np.tanh(omega * t2) - math.tanh(omega * t1)) / (omega * a0 * a0)
        else:
            I_inv = (np.tan(omega * t2) - math.tan(omega * t1)) / (omega * a0 * a0)
        safe = dt > 1e-12
        w_iso = np.where(safe, dt / np.where(safe, I_inv, 1.0), 1.0)
        ds2 = -(dt * dt) + w_iso * dr2
        C[i, i + 1 :] = ((dt > 0.0) & (ds2 <= 0.0)).astype(np.int8)
    return P, hasse_diagram(C)


def main() -> None:
    N = 360
    T = 0.70
    seeds = tuple(range(1, 13))

    # 1. Exact closed-form continuum integral for <tau^2> in 4D slab of height T
    tau2_cont = (4.0 / 21.0) * (T * T)
    jacobi_ent_slopes = []
    h0_weighted = []
    tau2_weighted = []

    for s in seeds:
        P, L, tau2 = flat_torus_and_tau2(N, s, t_half=T / 2.0)
        K_res, H_sp, K_ent, rc0 = compute_K_parts(P, L, z=1.0)
        # Exact Jacobi derivative d(RC_ent)/dR from Gibbons-Solodukhin delta H_sp = -(7/(120 ln 2)) * tau^2
        dH_dR = -(7.0 / (120.0 * math.log(2.0))) * tau2
        dK_dR_ent = K_res * dH_dR
        M_inv = np.linalg.inv(np.eye(N) + K_ent.T @ K_ent)
        dRC_dR_ent = (2.0 / math.log(2.0)) * float(np.trace(M_inv @ K_ent.T @ dK_dR_ent))
        jacobi_ent_slopes.append(-dRC_dR_ent / rc0)

        w = K_ent * K_ent
        mask = w > 1e-15
        h0_weighted.append(float(np.sum(w[mask] * H_sp[mask]) / np.sum(w[mask])))
        tau2_weighted.append(float(np.sum(w[mask] * tau2[mask]) / np.sum(w[mask])))

    # 2. Direct measured slope from volume-matched FLRW at w = 0.8 (R(0) = ±3.84)
    w_test = 0.8
    R_eff = 6.0 * w_test * w_test  # R(0) = 3.84
    rc_pos, rc_neg = [], []
    for s in seeds:
        Pp, Lp = vol_matched_flrw_L(N, w_test, +1, s, t_half=T / 2.0)
        Pn, Ln = vol_matched_flrw_L(N, w_test, -1, s, t_half=T / 2.0)
        rc_pos.append(compute_K_parts(Pp, Lp, z=1.0)[3])
        rc_neg.append(compute_K_parts(Pn, Ln, z=1.0)[3])
    rc_mid = 0.5 * (np.mean(rc_pos) + np.mean(rc_neg))
    c_R_measured = (np.mean(rc_neg) - np.mean(rc_pos)) / (2.0 * R_eff * rc_mid)

    c_R_cont_ent = (7.0 / (60.0 * math.log(2.0))) * tau2_cont / np.mean(h0_weighted)

    print("=== ANALYTICAL OPERATOR-TRACE INTEGRAL vs. MEASURED RICCI SLOPE c_R = -(d ln RC_ent / dR) ===")
    print(f"  Closed-form 4D slab <tau^2> = (4/21) T^2 = {tau2_cont:.5f}  (K_ent^2-weighted <tau^2> = {np.mean(tau2_weighted):.5f})")
    print(f"  K_ent^2-weighted <H_spatial> = {np.mean(h0_weighted):.4f} bits")
    print(f"  1. Closed-form continuum entropy-only prediction c_R^(cont) : {c_R_cont_ent:.5f}")
    print(f"  2. Exact Jacobi trace (Gibbons-Solodukhin dH only) c_R^(jac): {np.mean(jacobi_ent_slopes):.5f} ± {np.std(jacobi_ent_slopes):.5f}")
    print(f"  3. Measured FLRW slope (volume-matched R=±3.84) c_R^(meas)  : {c_R_measured:.5f}")
    print(f"  Ratio (Jacobi entropy term / total measured slope)          : {100.0 * np.mean(jacobi_ent_slopes) / c_R_measured:.1f}%")


if __name__ == "__main__":
    main()
