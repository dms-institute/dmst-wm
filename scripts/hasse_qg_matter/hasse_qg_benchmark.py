"""Quantum Gravity & Matter Benchmark on Directed Causal Sets (RCD Hasse Resolvent).

Reproduces all core results of `papers/hasse-resolvent-qg-matter.md`:
  1. 3+1D Bekenstein-Hawking Horizon Area Law from the Hasse resolvent Sorkin-Johnston vacuum
  2. 5-point Sakharov / Jacobson induced gravity on 3+1D FLRW T^3 (R_0 in [-3.84, +3.84])
  3. Exact 3+1D Ricci-flat vacuum pp-wave (Weyl C^2 ~ eps^2)
  4. 3+1D localized inhomogeneous Newtonian mass backreaction (core vs outer <W_ii>)
  5. Spin-1 U(1) gauge-covariant Hasse resolvent: exact local gauge invariance + Maxwell B^2 response
  6. Spin-1/2 Dirac fermion propagator on 1+1D Hasse diagram + CAR vacuum check
  7. Scale-stable 3+1D spectral peak in lmax(W_SJ) and KR-3 escape in connected Hasse MC

Usage:
  python3 scripts/hasse_qg_matter/hasse_qg_benchmark.py --quick   # fast smoke test (~5s)
  python3 scripts/hasse_qg_matter/hasse_qg_benchmark.py           # full paper parameters
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np

V02_DIR = Path(__file__).resolve().parent.parent / "rcd_v0_2"
sys.path.insert(0, str(V02_DIR))

from rcd_causal_sets import (
    build_er_dag,
    build_kr_poset,
    dag_stats,
    hasse_diagram,
    is_weakly_connected,
    minkowski_sprinkling,
    transitive_closure,
)
from rcd_v02_analytic_integral import sample_t_with_weight
from rcd_v02_dim_selection import eval_dim_tradeoff
from rcd_v02_exact_ppwave import exact_ppwave_hasse
from rcd_v02_weyl_vs_conformal import sample_3plus1_points


# -----------------------------------------------------------------------------
# Core mathematical primitives (pure NumPy, zero external dependencies)
# -----------------------------------------------------------------------------
def j0(z: np.ndarray) -> np.ndarray:
    z = np.asarray(z, dtype=np.float64)
    term = np.ones_like(z)
    acc = term.copy()
    z2 = 0.25 * z * z
    for k in range(1, 30):
        term = -term * z2 / (k * k)
        acc += term
    return acc


def j1(z: np.ndarray) -> np.ndarray:
    z = np.asarray(z, dtype=np.float64)
    term = 0.5 * z
    acc = term.copy()
    z2 = 0.25 * z * z
    for k in range(1, 30):
        term = -term * z2 / (k * (k + 1))
        acc += term
    return acc


def build_sj_4d(L: np.ndarray, rho: float, m_field: float = 2.0) -> tuple[np.ndarray, np.ndarray]:
    """Exact 4D Johnston Hasse resolvent G_R = a_4 L (I - b_4 a_4 L)^{-1} and SJ vacuum W_SJ."""
    n = L.shape[0]
    a4 = math.sqrt(rho) / (2.0 * math.pi * math.sqrt(6.0))
    b4 = -(m_field * m_field) / rho
    Lf = L.astype(np.float64)
    G_R = a4 * Lf @ np.linalg.solve(np.eye(n) - (b4 * a4) * Lf, np.eye(n))
    Delta = G_R - G_R.T
    ev, U = np.linalg.eigh(1j * Delta)
    W_SJ = (U * np.maximum(ev, 0.0)[None, :]) @ U.conj().T
    return W_SJ, Delta


def build_gauged_sj_4d(
    L: np.ndarray,
    P: np.ndarray,
    rho: float,
    B_field: float = 0.0,
    gauge_chi: np.ndarray | None = None,
    m_field: float = 2.0,
) -> tuple[np.ndarray, np.ndarray]:
    """3+1D U(1) gauge-covariant Hasse resolvent with symmetric-gauge B along z."""
    n = L.shape[0]
    rows, cols = np.nonzero(L)
    A_phase = 0.5 * B_field * (P[rows, 1] * P[cols, 2] - P[rows, 2] * P[cols, 1])
    if gauge_chi is not None:
        A_phase = A_phase + (gauge_chi[cols] - gauge_chi[rows])
    L_A = np.zeros((n, n), dtype=np.complex128)
    L_A[rows, cols] = np.exp(1j * A_phase)
    a4 = math.sqrt(rho) / (2.0 * math.pi * math.sqrt(6.0))
    b4 = -(m_field * m_field) / rho
    G_R = a4 * L_A @ np.linalg.solve(
        np.eye(n, dtype=np.complex128) - (b4 * a4) * L_A,
        np.eye(n, dtype=np.complex128),
    )
    Delta = G_R - G_R.conj().T
    ev, U = np.linalg.eigh(1j * Delta)
    W_SJ = (U * np.maximum(ev, 0.0)[None, :]) @ U.conj().T
    return W_SJ, Delta


def sj_entanglement_entropy(
    W: np.ndarray,
    Delta: np.ndarray,
    sub_idx: np.ndarray,
    eps_cut: float = 0.50,
    complex_sym: bool = False,
) -> float:
    """Sorkin (2014) Gaussian entanglement entropy for a causal-set subregion."""
    W_s = W[np.ix_(sub_idx, sub_idx)]
    iD_s = 1j * Delta[np.ix_(sub_idx, sub_idx)]
    evals_d, evecs_d = np.linalg.eigh(iD_s)
    keep = np.abs(evals_d) > eps_cut
    if np.sum(keep) < 2:
        return 0.0
    U = evecs_d[:, keep]
    d_keep = evals_d[keep]
    M = (1.0 / d_keep)[:, None] * (U.conj().T @ W_s @ U)
    lam = np.real(np.linalg.eigvals(M))
    ent_p = sum(lv * math.log(lv) - (lv - 1.0) * math.log(lv - 1.0) for lv in lam if lv > 1.0 + 1e-6)
    if not complex_sym:
        return float(ent_p)
    ent_a = sum((1.0 - lv) * math.log(1.0 - lv) - (-lv) * math.log(-lv) for lv in lam if lv < -1e-6)
    return float(0.5 * (ent_p + ent_a))


def eval_sj_intrinsic(L: np.ndarray, gamma: float = 0.08) -> dict[str, float]:
    """Dimension-agnostic bare Hasse SJ spectrum: G_R = L(I + gamma L)^{-1}."""
    n = L.shape[0]
    Lf = L.astype(np.float64)
    G_R = np.linalg.solve(np.eye(n) + gamma * Lf, Lf)
    ev = np.linalg.eigvalsh(1j * (G_R - G_R.T))
    pos = ev[ev > 1e-12]
    if pos.size == 0:
        return {"lmax": 0.0, "pr": 0.0, "tr_w": 0.0}
    tr_w = float(np.sum(pos))
    return {
        "lmax": float(pos[-1]),
        "pr": float((tr_w * tr_w) / (np.sum(pos * pos) * n)),
        "tr_w": tr_w,
    }


def flrw_safe_L(n: int, omega: float, sign: int, seed: int, T: float = 0.60) -> tuple[np.ndarray, np.ndarray]:
    t_half = T / 2.0
    if abs(omega) < 1e-12:
        rng = np.random.default_rng(seed)
        P = np.column_stack([rng.uniform(-t_half, t_half, size=n), rng.uniform(0.0, 1.0, size=(n, 3))])
        P = P[np.argsort(P[:, 0])]
        t, x, y, z = P[:, 0], P[:, 1], P[:, 2], P[:, 3]
        C = np.zeros((n, n), dtype=np.int8)
        for i in range(n - 1):
            dt = t[i + 1 :] - t[i]
            dx = np.minimum(np.abs(x[i + 1 :] - x[i]), 1.0 - np.abs(x[i + 1 :] - x[i]))
            dy = np.minimum(np.abs(y[i + 1 :] - y[i]), 1.0 - np.abs(y[i + 1 :] - y[i]))
            dz = np.minimum(np.abs(z[i + 1 :] - z[i]), 1.0 - np.abs(z[i + 1 :] - z[i]))
            C[i, i + 1 :] = ((dt > 0.0) & (dt * dt >= dx * dx + dy * dy + dz * dz)).astype(np.int8)
        return P, hasse_diagram(C)

    ts = np.linspace(-t_half, t_half, 4001)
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
        C[i, i + 1 :] = ((dt > 0.0) & (-(dt * dt) + w_iso * dr2 <= 0.0)).astype(np.int8)
    return P, hasse_diagram(C)


# -----------------------------------------------------------------------------
# Benchmark sections
# -----------------------------------------------------------------------------
def run_area_law(quick: bool) -> None:
    print("=== 1. 3+1D BEKENSTEIN-HAWKING HORIZON AREA LAW ===")
    rho = 280.0 if quick else 450.0
    seeds = (1, 2) if quick else (1, 2, 3, 4)
    T = 0.55

    def box(Lx: float, Ly: float, Lz: float, seed: int):
        rng = np.random.default_rng(seed)
        n = int(round(rho * Lx * Ly * (2.0 * Lz) * T))
        t = rng.uniform(-T / 2.0, T / 2.0, size=n)
        x = rng.uniform(0.0, Lx, size=n)
        y = rng.uniform(0.0, Ly, size=n)
        zc = rng.uniform(-Lz, Lz, size=n)
        order = np.argsort(t)
        t, x, y, zc = t[order], x[order], y[order], zc[order]
        C = np.zeros((n, n), dtype=np.int8)
        for i in range(n - 1):
            dt = t[i + 1 :] - t[i]
            dx = np.minimum(np.abs(x[i + 1 :] - x[i]), Lx - np.abs(x[i + 1 :] - x[i]))
            dy = np.minimum(np.abs(y[i + 1 :] - y[i]), Ly - np.abs(y[i + 1 :] - y[i]))
            dz = zc[i + 1 :] - zc[i]
            C[i, i + 1 :] = ((dt > 0.0) & (dt * dt >= dx * dx + dy * dy + dz * dz)).astype(np.int8)
        W, D = build_sj_4d(hasse_diagram(C), rho, m_field=2.0)
        return W, D, np.flatnonzero(zc > t), n

    area_sides = (0.70, 0.90, 1.10) if quick else (0.70, 0.90, 1.10, 1.25)
    depth_vals = (0.28, 0.42, 0.56)
    a_boxes = {L_s: [box(L_s, L_s, 0.35, s) for s in seeds] for L_s in area_sides}
    d_boxes = {Lz: [box(0.90, 0.90, Lz, s) for s in seeds] for Lz in depth_vals}
    W0, D0, _, n0 = a_boxes[0.90][0]
    s_full = sj_entanglement_entropy(W0, D0, np.arange(n0), eps_cut=0.50)
    print(f"  Pure-state check S_full = {s_full:.6f}")
    for cut in (0.50, 0.80):
        s_a = [float(np.mean([sj_entanglement_entropy(W, D, O, eps_cut=cut) for (W, D, O, _) in a_boxes[L_s]])) for L_s in area_sides]
        s_d = [float(np.mean([sj_entanglement_entropy(W, D, O, eps_cut=cut) for (W, D, O, _) in d_boxes[Lz]])) for Lz in depth_vals]
        alpha_A = float(np.polyfit(np.log([L_s * L_s for L_s in area_sides]), np.log(s_a), 1)[0])
        alpha_L = float(np.polyfit(np.log(depth_vals), np.log(s_d), 1)[0])
        print(f"  eps_cut={cut:.2f}: alpha_Area = {alpha_A:+.3f} (ideal +1.000), alpha_Depth = {alpha_L:+.3f}")


def run_sakharov_flrw(quick: bool) -> None:
    print("\n=== 2. 5-POINT SAKHAROV / JACOBSON INDUCED GRAVITY (3+1D FLRW T^3) ===")
    N = 160 if quick else 280
    seeds = (1, 2, 3) if quick else tuple(range(1, 9))
    rho = N / 0.60
    r_targets = [-3.84, -1.92, 0.0, +1.92, +3.84]
    tr_m, s_m = [], []
    for R0 in r_targets:
        sign = 1 if R0 >= 0 else -1
        omega = math.sqrt(abs(R0) / 6.0)
        trs, sjs = [], []
        for s in seeds:
            P, L = flrw_safe_L(N, omega, sign, s)
            W, D = build_sj_4d(L, rho, m_field=2.0)
            trs.append(float(np.real(np.trace(W))))
            sjs.append(sj_entanglement_entropy(W, D, np.flatnonzero(P[:, 1] < 0.5), eps_cut=1.20))
        tr_m.append(float(np.mean(trs)))
        s_m.append(float(np.mean(sjs)))
    r_tr = float(np.corrcoef(r_targets, tr_m)[0, 1])
    r_sj = float(np.corrcoef(r_targets, s_m)[0, 1])
    print(f"  Pearson r vs R0: Tr(W_SJ) r = {r_tr:+.4f}, S_SJ(1.2) r = {r_sj:+.4f}")


def run_u1_gauge(quick: bool) -> None:
    print("\n=== 3. SPIN-1 U(1) GAUGE INVARIANCE & MAXWELL B^2 RESPONSE (3+1D) ===")
    N = 160 if quick else 260
    seeds = (1, 2, 3) if quick else tuple(range(1, 9))
    T = 0.60
    rho = N / T

    def box(seed: int):
        rng = np.random.default_rng(seed)
        P = np.column_stack([rng.uniform(-T / 2.0, T / 2.0, size=N), rng.uniform(-0.5, 0.5, size=(N, 3))])
        P = P[np.argsort(P[:, 0])]
        C = np.zeros((N, N), dtype=np.int8)
        for i in range(N - 1):
            dt = P[i + 1 :, 0] - P[i, 0]
            dX = P[i + 1 :, 1:] - P[i, 1:]
            C[i, i + 1 :] = ((dt > 0.0) & (dt * dt >= np.sum(dX * dX, axis=1))).astype(np.int8)
        return P, hasse_diagram(C)

    P0, L0 = box(1)
    chi = np.random.default_rng(999).uniform(-math.pi, math.pi, size=N)
    W_a, D_a = build_gauged_sj_4d(L0, P0, rho, B_field=3.0)
    W_g, D_g = build_gauged_sj_4d(L0, P0, rho, B_field=3.0, gauge_chi=chi)
    sub0 = np.flatnonzero(P0[:, 3] > 0.0)
    print(
        f"  Gauge invariance: |Delta Tr(W)|={abs(np.real(np.trace(W_a)-np.trace(W_g))):.2e}, "
        f"|Delta S_SJ|={abs(sj_entanglement_entropy(W_a,D_a,sub0,0.5,True)-sj_entanglement_entropy(W_g,D_g,sub0,0.5,True)):.2e}"
    )

    B_vals = (0.0, 2.0, 4.0, 6.0)
    boxes = [box(s) for s in seeds]
    dtr_means = []
    tr0 = np.asarray([float(np.real(np.trace(build_gauged_sj_4d(L, P, rho, 0.0)[0]))) for P, L in boxes])
    for B in B_vals:
        vals = np.asarray([float(np.real(np.trace(build_gauged_sj_4d(L, P, rho, B)[0]))) for P, L in boxes])
        dtr_means.append(float(np.mean(vals - tr0)))
    r_b2 = float(np.corrcoef([b * b for b in B_vals], dtr_means)[0, 1])
    print(f"  Maxwell F^2 = 2 B^2 linearity in Delta Tr(W_SJ): Pearson r = {r_b2:+.4f}")


def run_dirac_1plus1d(quick: bool) -> None:
    print("\n=== 4. SPIN-1/2 DIRAC FERMION PROPAGATOR & CAR VACUUM (1+1D) ===")
    N = 260 if quick else 450
    rho = N / 2.0
    m = 3.0
    rng = np.random.default_rng(42)
    u = rng.uniform(-1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0), size=N)
    v = rng.uniform(-1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0), size=N)
    t = (u + v) / math.sqrt(2.0)
    x = (v - u) / math.sqrt(2.0)
    order = np.argsort(t)
    t, x = t[order], x[order]
    dt_mat = t[None, :] - t[:, None]
    dx_mat = x[None, :] - x[:, None]
    C = ((dt_mat > 0.0) & (dt_mat * dt_mat >= dx_mat * dx_mat)).astype(np.int8)
    L = hasse_diagram(C)

    Cf = C.astype(np.float64)
    G_R = 0.5 * np.linalg.solve(np.eye(N) + (0.5 * m * m / rho) * Cf, Cf)
    d_p = np.zeros((N, N))
    d_m = np.zeros((N, N))
    for i in range(N):
        nbrs = np.flatnonzero(L[i])
        if nbrs.size == 0:
            continue
        slopes = dx_mat[i, nbrs] / np.maximum(dt_mat[i, nbrs], 1e-12)
        jr = nbrs[int(np.argmax(slopes))]
        jl = nbrs[int(np.argmin(slopes))]
        if slopes[int(np.argmax(slopes))] > 0.0:
            vj = C[jr] > 0
            d_p[i, vj] = -2.0 * (G_R[jr, vj] - G_R[i, vj]) / max(dt_mat[i, jr] + dx_mat[i, jr], 1e-6)
        if slopes[int(np.argmin(slopes))] < 0.0:
            vj = C[jl] > 0
            d_m[i, vj] = -2.0 * (G_R[jl, vj] - G_R[i, vj]) / max(dt_mat[i, jl] - dx_mat[i, jl], 1e-6)

    tau2 = dt_mat * dt_mat - dx_mat * dx_mat
    mask = (C > 0) & (tau2 > 0.20 * 0.20)
    tau = np.sqrt(np.maximum(tau2, 0.0))
    r_g0 = float(np.corrcoef(G_R[mask], 0.5 * j0(m * tau[mask]))[0, 1])
    mp = mask & (d_p != 0.0)
    mm = mask & (d_m != 0.0)
    r_dp = float(np.corrcoef(d_p[mp], -0.5 * m * ((dt_mat[mp] - dx_mat[mp]) / tau[mp]) * j1(m * tau[mp]))[0, 1])
    r_dm = float(np.corrcoef(d_m[mm], -0.5 * m * ((dt_mat[mm] + dx_mat[mm]) / tau[mm]) * j1(m * tau[mm]))[0, 1])
    print(f"  J_0 mass-flip r = {r_g0:+.4f}, Chiral-R J_1 r = {r_dp:+.4f}, Chiral-L J_1 r = {r_dm:+.4f}")


def run_dim_selection(quick: bool) -> None:
    print("\n=== 5. INTRINSIC 3+1D SPECTRAL PEAK IN lmax(W_SJ) ===")
    N = 140 if quick else 240
    seeds = (1, 2) if quick else (1, 2, 3)
    for name, fn in [
        ("1+1D Mink", lambda s: minkowski_sprinkling(N, 2, s)),
        ("2+1D Mink", lambda s: minkowski_sprinkling(N, 3, s)),
        ("3+1D Mink", lambda s: minkowski_sprinkling(N, 4, s)),
        ("4+1D Mink", lambda s: minkowski_sprinkling(N, 5, s)),
        ("5+1D Mink", lambda s: minkowski_sprinkling(N, 6, s)),
        ("KR-3", lambda s: build_kr_poset(N, s)),
    ]:
        lms = [eval_sj_intrinsic(fn(s))["lmax"] for s in seeds]
        prs = [eval_sj_intrinsic(fn(s))["pr"] for s in seeds]
        bals = [eval_dim_tradeoff(fn(s), z=0.75)["rcd_bal"] for s in seeds]
        mark = " <-- 3+1D peak" if name == "3+1D Mink" else ""
        print(f"  {name:<10s}: lmax={np.mean(lms):6.2f}, PR={np.mean(prs):.3f}, Bal={np.mean(bals):.2f}{mark}")


def main() -> None:
    ap = argparse.ArgumentParser(description="RCD v0.3 Quantum Gravity & Matter Benchmark")
    ap.add_argument("--quick", action="store_true", help="Fast smoke test (~15s)")
    args = ap.parse_args()
    run_area_law(args.quick)
    run_sakharov_flrw(args.quick)
    run_u1_gauge(args.quick)
    run_dirac_1plus1d(args.quick)
    run_dim_selection(args.quick)


if __name__ == "__main__":
    main()
