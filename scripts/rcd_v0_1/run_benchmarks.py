"""Self-contained benchmark suite for RCD v0.1 (requires only NumPy).

Reproduces every physical, PDE, Game of Life, observational, and reflection-positivity
result reported in papers/rcd-v0.1.md.
"""

from __future__ import annotations

import numpy as np

from rcd_core import estimate_step_operator_ridge, powers_from_step, rcd_v01


def bench_1_physical_regimes(n: int = 20, c: float = 0.5):
    print("=== 1. UNIFORM-GAIN SPACETIME BENCHMARKS (N=20, c=0.5, unified |S|=N+||K1||_F^2) ===")
    rng = np.random.default_rng(42)
    rows = []

    A_gas = np.zeros((n, n))
    for i in range(n - 1):
        A_gas[i, i + 1] = A_gas[i + 1, i] = 0.12
    rows.append(("Thermal gas (damped 0.12)", *powers_from_step(A_gas), A_gas))

    K_rock = [np.ones((n, n)) / n for _ in range(2, 7)]
    rows.append(("Rigid rock (rank-1, norm)", K_rock, np.zeros((n, n), dtype=bool), np.ones((n, n)) / n))

    A_open = np.zeros((n, n))
    for i in range(n - 1):
        A_open[i + 1, i] = c
    rows.append(("Open 1D ray (c=0.5)", *powers_from_step(A_open), A_open))

    A_ring = np.zeros((n, n))
    for i in range(n):
        A_ring[(i + 1) % n, i] = A_ring[(i - 1) % n, i] = c
    rows.append(("Resonant 1D ring (c=0.5)", *powers_from_step(A_ring), A_ring))

    A_sw = np.zeros((n, n))
    for i in range(n):
        A_sw[(i + 1) % n, i] = c
        A_sw[(i - 1) % n, i] = c * 0.5
    for _ in range(n):
        u, v = rng.integers(0, n, size=2)
        if u != v:
            A_sw[u, v] = c * rng.choice([-1.0, 1.0])
    rows.append(("Active feedback web (c=0.5)", *powers_from_step(A_sw), A_sw))

    A_star = np.zeros((n, n))
    for i in range(1, n):
        A_star[0, i] = A_star[i, 0] = c
    rows.append(("Star hub (1-scalar, c=0.5)", *powers_from_step(A_star), A_star))

    A_mhub = np.zeros((n, n))
    for core in range(3):
        for i in range(3, n):
            if (i + core) % 2 == 0:
                A_mhub[core, i] = A_mhub[i, core] = c
    A_mhub[0, 1] = A_mhub[1, 2] = A_mhub[2, 0] = c
    rows.append(("3-core multi-channel hub", *powers_from_step(A_mhub), A_mhub))

    print(f"  {'System':<28} | {'RC (bits)':>9} | {'|S|':>7} | {'RCD':>9} | {'eff_rank':>8}")
    print("  " + "-" * 72)
    for name, K_l, dm, K1 in rows:
        rc, rcd, denom, rk = rcd_v01(K_l, K_direct=K1, direct_mask=dm)
        print(f"  {name:<28} | {rc:>9.4f} | {denom:>7.2f} | {rcd:>9.5f} | {rk:>8.2f}")


def bench_2_scaling():
    print("\n=== 2. RIGID ROCK DECAY (1/N) & 1D RING SCALE INVARIANCE ===")
    print("  Rigid rock (normalized rank-1):")
    for n in (10, 20, 40, 80, 200):
        K_rock = [np.ones((n, n)) / n for _ in range(2, 7)]
        rc, rcd, denom, _ = rcd_v01(K_rock, K_direct=np.ones((n, n)) / n)
        print(f"    N={n:3d}: RC={rc:.5f}, |S|={denom:6.2f}, RCD={rcd:.6f}")

    print("  1D ring spatial refinement (c=0.45):")
    for n in (10, 20, 40, 80):
        Ar = np.zeros((n, n))
        for i in range(n):
            Ar[(i + 1) % n, i] = Ar[(i - 1) % n, i] = 0.45
        K_l, dm = powers_from_step(Ar)
        rc, rcd, denom, _ = rcd_v01(K_l, K_direct=Ar, direct_mask=dm)
        print(f"    N={n:3d}: RC={rc:.4f}, |S|={denom:6.2f}, RCD={rcd:.6f}")


def bench_3_additivity_and_recursion():
    print("\n=== 3. EXACT ADDITIVITY & OPTION A -> OPTION B RECURSION ===")
    rng = np.random.default_rng(7)
    m = 10
    A1 = np.zeros((m, m))
    for i in range(m):
        A1[(i + 1) % m, i] = 0.45
        A1[(i + 2) % m, i] = 0.20
    A_dis = np.block([[A1, np.zeros((m, m))], [np.zeros((m, m)), A1]])
    A_cpl = A_dis.copy()
    for _ in range(8):
        u, v = int(rng.integers(0, m)), m + int(rng.integers(0, m))
        A_cpl[u, v] = A_cpl[v, u] = 0.35

    K_A, dm_A = powers_from_step(A1)
    K_dis, dm_dis = powers_from_step(A_dis)
    K_cpl, dm_cpl = powers_from_step(A_cpl)
    rc_A, _, _, _ = rcd_v01(K_A, K_direct=A1, direct_mask=dm_A)
    rc_dis, _, _, _ = rcd_v01(K_dis, K_direct=A_dis, direct_mask=dm_dis)
    rc_cpl, _, _, _ = rcd_v01(K_cpl, K_direct=A_cpl, direct_mask=dm_cpl)
    print(f"  Disjoint A || B: RC={rc_dis:.4f} vs 2*RC(A)={2*rc_A:.4f} (diff={rc_dis - 2*rc_A:+.2e})")
    print(f"  Coupled A <-> B: RC={rc_cpl:.4f} (beat-the-parts excess={rc_cpl - 2*rc_A:+.4f} bits)")

    # Two-level recursion: 4 clusters [1,6], [9,14], [17,22], [25,30] in 32-cell gas
    N = 32
    A = np.zeros((N, N))
    for i in range(N - 1):
        A[i, i + 1] = A[i + 1, i] = 0.08
    for s, e in [(1, 6), (9, 14), (17, 22), (25, 30)]:
        sz = e - s + 1
        for i in range(sz):
            A[s + (i + 1) % sz, s + i] = A[s + (i - 1) % sz, s + i] = 0.55
    A[9, 6] = A[17, 14] = A[25, 22] = A[1, 30] = 0.25

    all_tubes = []
    for a in range(N):
        for b in range(a + 2, N):
            sub = A[a : b + 1, a : b + 1]
            K_l, dm = powers_from_step(sub)
            rc, rcd, _, _ = rcd_v01(K_l, K_direct=sub, direct_mask=dm)
            all_tubes.append((rcd, rc, a, b))
    all_tubes.sort(reverse=True)
    motifs = []
    for rcd, rc, a, b in all_tubes:
        if rcd > 0.002 and all(b < da or a > db for _, _, da, db in motifs):
            motifs.append((rcd, rc, a, b))
    motifs.sort(key=lambda x: x[2])
    print("  Level-0 Option A discovered motifs (true = [1,6], [9,14], [17,22], [25,30]):")
    for idx, (rcd, rc, a, b) in enumerate(motifs):
        print(f"    M{idx}: [{a:2d}, {b:2d}]  RCD_0={rcd:.5f}, RC_0={rc:.4f}")
    k = len(motifs)
    A_L1 = np.zeros((k, k))
    for i, (_, _, ai, bi) in enumerate(motifs):
        for j, (_, _, aj, bj) in enumerate(motifs):
            if i != j:
                A_L1[j, i] = float(np.linalg.norm(A[aj : bj + 1, ai : bi + 1], ord=2))
    K_l1, dm1 = powers_from_step(A_L1)
    rc1, rcd1, _, _ = rcd_v01(K_l1, K_direct=A_L1, direct_mask=dm1)
    print(f"  Level-1 motif web (k={k}): RC_1={rc1:.5f} bits, RCD_1={rcd1:.5f}")


def bench_4_observational_and_confounder():
    print("\n=== 4. OBSERVATIONAL ESTIMATOR & CONFOUNDER RESISTANCE ===")
    rng = np.random.default_rng(7)
    N = 18
    A = np.zeros((N, N))
    for i in range(N - 1):
        A[i, i + 1] = A[i + 1, i] = 0.08
    for s, e in [(1, 6), (11, 16)]:
        m = e - s + 1
        for i in range(m):
            A[s + (i + 1) % m, s + i] = A[s + (i - 1) % m, s + i] = 0.42
    T = 5000
    X = np.zeros((T, N))
    for t in range(T - 1):
        X[t + 1] = np.tanh(A @ X[t]) + 0.25 * rng.standard_normal(N)
    A_hat = estimate_step_operator_ridge(X[500:], lam=1e-2, thresh_sigma=3.0)

    scores = []
    for a in range(N):
        for b in range(a + 2, N):
            sub = A_hat[a : b + 1, a : b + 1]
            K_l, dm = powers_from_step(sub)
            _, rcd, _, _ = rcd_v01(K_l, K_direct=sub, direct_mask=dm)
            scores.append((rcd, a, b))
    scores.sort(reverse=True)
    print(f"  Observational Option A top 2 tubes (true = [1,6], [11,16]): {[(a, b, round(r, 5)) for r, a, b in scores[:2]]}")

    # Shared external AR(1) clock driving uncoupled gas
    u = np.zeros(4000)
    for t in range(3999):
        u[t + 1] = 0.85 * u[t] + 0.5 * rng.standard_normal()
    Y = np.zeros((4000, 10))
    for t in range(3999):
        Y[t + 1] = 0.1 * Y[t] + 0.8 * u[t] + 0.25 * rng.standard_normal(10)
    Y = Y[500:]
    corr2 = np.corrcoef(Y[2:].T, Y[:-2].T)[:10, 10:]
    _, rcd_naive, _, _ = rcd_v01([corr2], denom=10.0, lags=[2])
    A_mv = estimate_step_operator_ridge(Y, lam=1e-2, thresh_sigma=3.0)
    K_mv, dm_mv = powers_from_step(A_mv)
    _, rcd_mv, _, _ = rcd_v01(K_mv, K_direct=A_mv, direct_mask=dm_mv)
    print(f"  Confounded uncoupled gas: naive lag-2 corr RCD={rcd_naive:.4f} vs multivariate obs RCD={rcd_mv:.4f}")


def bench_5_nonlinear_tanh_field():
    print("\n=== 5. TRUE NUMERICAL INTERVENTIONAL JACOBIAN (NONLINEAR tanh FIELD) ===")
    rng = np.random.default_rng(11)
    N = 20
    W0 = np.zeros((N, N))
    for i in range(N):
        W0[(i + 1) % N, i] = 1.0
        W0[(i - 1) % N, i] = 0.5
    for _ in range(N):
        u, v = rng.integers(0, N, size=2)
        if u != v:
            W0[u, v] = rng.choice([-1.0, 1.0])
    W0 /= max(abs(np.linalg.eigvals(W0)))
    dmask = (np.abs(W0) > 1e-12) | (np.abs(W0.T) > 1e-12)

    def eval_tanh(W, dm):
        x = 0.3 * rng.standard_normal(N)
        traj = []
        for t in range(300):
            x = np.tanh(W @ x) + 0.05 * rng.standard_normal(N)
            if t >= 150:
                traj.append(x.copy())
        eps = 1e-3
        rcs, rcds, rks = [], [], []
        for idx in np.linspace(0, len(traj) - 1, 20, dtype=int):
            x0 = traj[idx]
            batch = np.repeat(x0[None, :], N + 1, axis=0)
            for j in range(N):
                batch[j + 1, j] += eps
            K_list, K1 = [], None
            for step in range(1, 7):
                batch = np.tanh(batch @ W.T)
                J = ((batch[1:] - batch[0:1]) / eps).T
                if step == 1:
                    K1 = J
                else:
                    K_list.append(J)
            rc, rcd, _, rk = rcd_v01(K_list, K_direct=K1, direct_mask=dm)
            rcs.append(rc)
            rcds.append(rcd)
            rks.append(rk)
        return float(np.mean(rcs)), float(np.mean(rcds)), float(np.mean(rks))

    for label, W, dm in [
        ("Subcritical gas (g=0.3)", 0.3 * W0, dmask),
        ("Mild active (g=0.8)", 0.8 * W0, dmask),
        ("Critical / active (g=1.2)", 1.2 * W0, dmask),
        ("Strongly active (g=2.0)", 2.0 * W0, dmask),
        ("Saturated chaos (g=5.0)", 5.0 * W0, dmask),
        ("Synchronized lock-in (rank-1)", np.full((N, N), 2.0 / N), np.zeros((N, N), dtype=bool)),
    ]:
        rc, rcd, rk = eval_tanh(W, dm)
        print(f"  {label:<30}: RC={rc:.4f}, RCD={rcd:.5f}, eff_rank={rk:.2f}")


def bench_6_gray_scott_2d():
    print("\n=== 6. CONTINUOUS 2D GRAY-SCOTT PDE (24x24, 5x5 SLIDING TUBE) ===")
    H, W = 24, 24

    def lap_p(Z):
        return np.roll(Z, 1, -2) + np.roll(Z, -1, -2) + np.roll(Z, 1, -1) + np.roll(Z, -1, -1) - 4 * Z

    def lap_fix(Z, pad):
        full = np.broadcast_to(pad, Z.shape[:-2] + pad.shape).copy()
        full[..., 1:-1, 1:-1] = Z
        return full[..., :-2, 1:-1] + full[..., 2:, 1:-1] + full[..., 1:-1, :-2] + full[..., 1:-1, 2:] - 4 * Z

    def sim(F, k, steps, seeds=None, pure_diff=False):
        U, V = np.ones((H, W)), np.zeros((H, W))
        if seeds:
            for sr, sc in seeds:
                for dr in range(-2, 3):
                    for dc in range(-2, 3):
                        U[(sr + dr) % H, (sc + dc) % W] = 0.5
                        V[(sr + dr) % H, (sc + dc) % W] = 0.5
        for _ in range(steps):
            Lu, Lv = lap_p(U), lap_p(V)
            if pure_diff:
                U, V = U + 0.16 * Lu, V + 0.08 * Lv
            else:
                uvv = U * V * V
                U = np.clip(U + 0.16 * Lu - uvv + F * (1 - U), 0, 1)
                V = np.clip(V + 0.08 * Lv + uvv - (F + k) * V, 0, 1)
        return U, V

    half = 2
    h = w = 5
    np_ = 25
    dmask = np.zeros((np_, np_), dtype=bool)
    for r in range(h):
        for c_i in range(w):
            u = r * w + c_i
            for dr, dc in [(0, 0), (-1, 0), (1, 0), (0, -1), (0, 1)]:
                nr, nc = r + dr, c_i + dc
                if 0 <= nr < h and 0 <= nc < w:
                    dmask[nr * w + nc, u] = True

    def scan(U, V, F, k, pure_diff=False):
        out = np.zeros((H, W))
        eps = 1e-4
        for r in range(H):
            for c_i in range(W):
                rs = [(r + d) % H for d in range(-half - 1, half + 2)]
                cs = [(c_i + d) % W for d in range(-half - 1, half + 2)]
                Up, Vp = U[np.ix_(rs, cs)], V[np.ix_(rs, cs)]
                Ub = np.broadcast_to(Up[1:-1, 1:-1], (np_ + 1, h, w)).copy()
                Vb = np.broadcast_to(Vp[1:-1, 1:-1], (np_ + 1, h, w)).copy()
                for j in range(np_):
                    rr, cc = divmod(j, w)
                    Vb[j + 1, rr, cc] += eps
                G = np.zeros((np_, np_))
                dflux = 0.0
                for tau in range(1, 7):
                    for _ in range(4):
                        Lu, Lv = lap_fix(Ub, Up), lap_fix(Vb, Vp)
                        if pure_diff:
                            Ub, Vb = Ub + 0.16 * Lu, Vb + 0.08 * Lv
                        else:
                            uvv = Ub * Vb * Vb
                            Ub = Ub + 0.16 * Lu - uvv + F * (1 - Ub)
                            Vb = Vb + 0.08 * Lv + uvv - (F + k) * Vb
                    dV = (Vb[1:] - Vb[0:1]).reshape(np_, np_).T / eps
                    dU = (Ub[1:] - Ub[0:1]).reshape(np_, np_).T / eps
                    if tau == 1:
                        np.fill_diagonal(dV, 0.0)
                        np.fill_diagonal(dU, 0.0)
                        dflux = float(np.sum(dV ** 2) + np.sum(dU ** 2))
                    else:
                        dV[dmask] = 0.0
                        dU[dmask] = 0.0
                        G += (1.0 / (tau ** 4)) * (dV.T @ dV + dU.T @ dU)
                ev = np.maximum(np.linalg.eigvalsh(G), 0.0)
                out[r, c_i] = float(np.sum(np.log2(1.0 + ev))) / (float(np_) + dflux)
        return out

    for name, F, k, seeds, p_diff, steps in [
        ("Pure 2D diffusion", 0.0, 0.0, None, True, 200),
        ("Uniform dead eq", 0.030, 0.060, None, False, 500),
        ("Self-maintaining Turing bands", 0.030, 0.060, [(7, 7), (17, 17)], False, 1500),
        ("Chaotic pulsing waves", 0.022, 0.051, [(6, 6), (12, 16), (18, 8)], False, 2000),
    ]:
        U, V = sim(F, k, steps, seeds=seeds, pure_diff=p_diff)
        rmap = scan(U, V, F, k, pure_diff=p_diff)
        extra = ""
        if "Turing" in name:
            r_corr = float(np.corrcoef(V.ravel(), rmap.ravel())[0, 1])
            contrast = rmap[V > 0.10].mean() / (rmap[V < 0.01].mean() + 1e-12)
            extra = f" | r(V,RCD)={r_corr:+.4f}, contrast={contrast:.1f}x"
        print(f"  {name:<30}: mean={rmap.mean():.5f}, max={rmap.max():.5f}{extra}")


def bench_7_game_of_life():
    print("\n=== 7. CONWAY'S GAME OF LIFE (EXACT BIT-FLIP RCD & GLIDER VELOCITY) ===")
    H, W = 16, 16

    def gol_step(b):
        nbrs = sum(np.roll(np.roll(b, dr, -2), dc, -1) for dr in (-1, 0, 1) for dc in (-1, 0, 1) if (dr, dc) != (0, 0))
        return (((b == 1) & ((nbrs == 2) | (nbrs == 3))) | ((b == 0) & (nbrs == 3))).astype(np.int8)

    def gol_rcd(board, center=(7, 7), half=2, vel=(0.0, 0.0), lmax=6):
        h = w = 2 * half + 1
        n = h * w
        dmask = np.zeros((n, n), dtype=bool)
        for r in range(h):
            for c_i in range(w):
                u = r * w + c_i
                for dr in (-1, 0, 1):
                    for dc in (-1, 0, 1):
                        nr, nc = r + dr, c_i + dc
                        if 0 <= nr < h and 0 <= nc < w:
                            dmask[nr * w + nc, u] = True
        batch = np.broadcast_to(board, (n + 1, H, W)).copy()
        for j in range(n):
            dr, dc = divmod(j, w)
            batch[j + 1, (center[0] + dr - half) % H, (center[1] + dc - half) % W] ^= 1
        K_list, cur = [], batch
        for tau in range(1, lmax + 1):
            cur = gol_step(cur)
            if tau >= 2:
                sr, sc = int(round(center[0] + vel[0] * tau)), int(round(center[1] + vel[1] * tau))
                rs = [(sr + d) % H for d in range(-half, half + 1)]
                cs = [(sc + d) % W for d in range(-half, half + 1)]
                sub = cur[:, rs, :][:, :, cs]
                K_list.append((sub[1:] - sub[0:1]).reshape(n, n).T.astype(float))
        return rcd_v01(K_list, direct_mask=dmask, denom=float(n))

    b_empty = np.zeros((H, W), dtype=np.int8)
    b_block = np.zeros((H, W), dtype=np.int8)
    b_block[7:9, 7:9] = 1
    b_blinker = np.zeros((H, W), dtype=np.int8)
    b_blinker[7, 6:9] = 1
    b_glider = np.zeros((H, W), dtype=np.int8)
    for r, c_i in [(6, 7), (7, 8), (8, 6), (8, 7), (8, 8)]:
        b_glider[r, c_i] = 1
    rng = np.random.default_rng(42)
    b_soup = rng.integers(0, 2, size=(H, W), dtype=np.int8)
    for _ in range(10):
        b_soup = gol_step(b_soup)

    for name, b, vel in [
        ("Empty space", b_empty, (0.0, 0.0)),
        ("Chaotic GoL soup", b_soup, (0.0, 0.0)),
        ("Static 2x2 block", b_block, (0.0, 0.0)),
        ("Period-2 blinker", b_blinker, (0.0, 0.0)),
        ("Glider (stationary v=0)", b_glider, (0.0, 0.0)),
        ("Glider (co-moving v=+.25)", b_glider, (0.25, 0.25)),
        ("Glider (wrong-way v=-.25)", b_glider, (-0.25, -0.25)),
    ]:
        rc, rcd, _, rk = gol_rcd(b, vel=vel)
        print(f"  {name:<26}: RC={rc:.4f}, RCD={rcd:.5f}, eff_rank={rk:.2f}")

    vels = []
    for vr in (-0.25, 0.0, 0.25, 0.5):
        for vc in (-0.25, 0.0, 0.25, 0.5):
            _, rcd, _, _ = gol_rcd(b_glider, half=1, vel=(vr, vc), lmax=8)
            vels.append((rcd, vr, vc))
    vels.sort(reverse=True)
    print(f"  Option A glider velocity #1 peak (3x3 tube, lmax=8): v=({vels[0][1]:+.2f}, {vels[0][2]:+.2f}), RCD={vels[0][0]:.5f}")


def bench_8_reflection_positivity():
    print("\n=== 8. 6-NODE OSTERWALDER-SCHRADER REFLECTION POSITIVITY CHECK ===")
    internal_pairs = [(0, 1), (1, 2), (0, 2)]
    cross_pairs = [(2, 3), (1, 4)]

    def build_A(bp, bf, bc, w=0.5):
        A = np.zeros((6, 6))
        for k, (u, v) in enumerate(internal_pairs):
            if (bp >> k) & 1:
                A[u, v] = A[v, u] = w
            if (bf >> k) & 1:
                A[5 - u, 5 - v] = A[5 - v, 5 - u] = w
        for k, (u, v) in enumerate(cross_pairs):
            if (bc >> k) & 1:
                A[u, v] = A[v, u] = w
        return A

    RC_tab = np.zeros((8, 8, 4))
    for a in range(8):
        for b in range(8):
            for c_i in range(4):
                A = build_A(a, b, c_i)
                K_l, dm = powers_from_step(A, lmax=4)
                RC_tab[a, b, c_i], _, _, _ = rcd_v01(K_l, K_direct=A, direct_mask=dm)

    for label, beta in [("beta=0.5", 0.5), ("beta=ln(2) [W=det(I+G)]", np.log(2)), ("beta=1.0", 1.0), ("beta=2.0", 2.0)]:
        M = np.sum(np.exp(beta * RC_tab), axis=2)
        min_ev = float(np.linalg.eigvalsh(M).min())
        print(f"  {label:<25}: min_eig={min_ev:+.5e} ({'PASS' if min_ev >= -1e-10 else 'FAIL'})")


if __name__ == "__main__":
    bench_1_physical_regimes()
    bench_2_scaling()
    bench_3_additivity_and_recursion()
    bench_4_observational_and_confounder()
    bench_5_nonlinear_tanh_field()
    bench_6_gray_scott_2d()
    bench_7_game_of_life()
    bench_8_reflection_positivity()
