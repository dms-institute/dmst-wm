#!/usr/bin/env python3
"""
Three referee stress tests for RCD v0.2 (papers/rcd-v0.2.md):
  1. Large-N scaling (N=360, 700, 1000) head-to-head vs smeared & unsmeared 4D BD.
  2. Local vs. non-local diamond-depth decomposition of the Ricci signal.
  3. Dynamical Monte Carlo (Metropolis) test starting from a KR-3 poset (N=64).
"""
from __future__ import annotations

import math
import time
import numpy as np

from rcd_v02_benchmark import (
    build_kr_poset,
    eval_rcd_v02,
    exact_kasner_hasse,
    hasse_diagram,
    normalized_dag_adj,
    smeared_bd_4d,
    snr,
    transitive_closure,
    vol_matched_flrw_hasse,
)


def eval_rcd_by_depth(L: np.ndarray, z: float = 0.50) -> dict[str, float]:
    """Compute RCD v0.2 and decompose K_ent by causal-diamond depth (local vs non-local)."""
    n = L.shape[0]
    e = float(L.sum())
    I = np.eye(n)
    A = normalized_dag_adj(L)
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
    K_ent = np.zeros_like(K_res)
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
        H_sp = np.maximum(0.0, H_int - np.log2(d_vec))
        K_ent[i, jv] = K_res[i, jv] * H_sp

    def score_mat(M: np.ndarray) -> float:
        ev = np.maximum(np.linalg.eigvalsh(M.T @ M), 0.0)
        return float(np.sum(np.log2(1.0 + ev))) / (n + e) * 1000.0

    out = {"full": score_mat(K_ent), "max_depth": int(depth.max())}
    for label, mask in [
        ("d2_only", depth == 2),
        ("d_le_3", (depth >= 2) & (depth <= 3)),
        ("d_ge_4", depth >= 4),
    ]:
        M = np.where(mask, K_ent, 0.0)
        out[label] = score_mat(M)
    return out


def test1_large_n():
    print("=" * 72)
    print("TEST 1: Large-N Scaling vs 4D Benincasa-Dowker (N = 360, 700, 1000)")
    print("=" * 72)
    for N, n_seeds in [(360, 8), (700, 6), (1000, 6)]:
        t0 = time.time()
        seeds = list(range(1, n_seeds + 1))
        L_flat = [vol_matched_flrw_hasse(N, 0.0, 1, s) for s in seeds]
        L_cosh = [vol_matched_flrw_hasse(N, 1.2, +1, s) for s in seeds]
        L_cos = [vol_matched_flrw_hasse(N, 1.2, -1, s) for s in seeds]
        L_kas = [exact_kasner_hasse(N, 2.0, s) for s in seeds]

        t_gen = time.time() - t0
        print(f"\n--- N = {N} ({n_seeds} seeds; causal-set generation {t_gen:.1f}s) ---")
        for z in [0.50, 1.00]:
            rf = np.array([eval_rcd_v02(L, z=z)["rcd_1e3"] for L in L_flat])
            rp = np.array([eval_rcd_v02(L, z=z)["rcd_1e3"] for L in L_cosh])
            rn = np.array([eval_rcd_v02(L, z=z)["rcd_1e3"] for L in L_cos])
            rk = np.array([eval_rcd_v02(L, z=z)["rcd_1e3"] for L in L_kas])
            d_ricci = rn - rp
            d_weyl = rk - rf
            print(
                f"  RCD v0.2 (z={z:.2f}) | Ricci(cos-cosh): mean={d_ricci.mean():+.4f}, SNR={snr(rn, rp):.2f} "
                f"| Weyl(Kas-flat): mean={d_weyl.mean():+.4f}, SNR={snr(rk, rf):.2f}"
            )

        for eps in [1.00, 0.25, 0.10, 0.05]:
            bf = np.array([smeared_bd_4d(L, eps) for L in L_flat])
            bp = np.array([smeared_bd_4d(L, eps) for L in L_cosh])
            bn = np.array([smeared_bd_4d(L, eps) for L in L_cos])
            bk = np.array([smeared_bd_4d(L, eps) for L in L_kas])
            print(
                f"  4D BD   (eps={eps:.2f}) | Ricci(cos-cosh): SNR={snr(bn, bp):.2f} "
                f"| Weyl(Kas-flat): SNR={snr(bk, bf):.2f}"
            )
        print(f"  [N={N} total elapsed: {time.time() - t0:.1f}s]")


def test2_locality():
    print("\n" + "=" * 72)
    print("TEST 2: Local (depth <= 3) vs Non-Local (depth >= 4) Ricci Decomposition")
    print("=" * 72)
    for N, n_seeds in [(360, 8), (700, 6)]:
        seeds = list(range(1, n_seeds + 1))
        L_cosh = [vol_matched_flrw_hasse(N, 1.2, +1, s) for s in seeds]
        L_cos = [vol_matched_flrw_hasse(N, 1.2, -1, s) for s in seeds]
        for z in [0.50, 1.00]:
            res_p = [eval_rcd_by_depth(L, z=z) for L in L_cosh]
            res_n = [eval_rcd_by_depth(L, z=z) for L in L_cos]
            print(f"\n--- N = {N}, z = {z:.2f} (max_depth avg = {np.mean([r['max_depth'] for r in res_n]):.1f}) ---")
            for k in ["full", "d2_only", "d_le_3", "d_ge_4"]:
                vp = np.array([r[k] for r in res_p])
                vn = np.array([r[k] for r in res_n])
                diff = vn - vp
                print(f"  {k:8s}: cos={vn.mean():.4f}, cosh={vp.mean():.4f}, delta={diff.mean():+.4f}, SNR={snr(vn, vp):.2f}")


def dag_max_depth(L: np.ndarray) -> tuple[int, float]:
    n = L.shape[0]
    depth = np.full((n, n), -1, dtype=np.int16)
    L_bool = L > 0.5
    for i in range(n - 1, -1, -1):
        depth[i, i] = 0
        nbrs = np.flatnonzero(L_bool[i])
        if len(nbrs) > 0:
            sub = depth[nbrs]
            best = np.max(np.where(sub >= 0, sub + 1, -1), axis=0)
            depth[i] = np.maximum(depth[i], best)
    valid = depth >= 2
    deep = depth >= 3
    frac_deep = float(deep.sum()) / max(int(valid.sum()), 1)
    return int(depth.max()), frac_deep


def test3_mc_kr_escape():
    print("\n" + "=" * 72)
    print("TEST 3: Dynamical Monte Carlo Escape from KR-3 Poset (N = 64)")
    print("=" * 72)
    N = 64
    steps = 400
    for obj_name in ["rcd_z050", "bal_plus_rcd_z050"]:
        final_depths, final_rcds, final_bals, final_frac_deep = [], [], [], []
        for seed in [1, 2, 3]:
            rng = np.random.default_rng(100 + seed)
            L = build_kr_poset(N, seed)
            C = transitive_closure(L)
            L = hasse_diagram(C)

            def score(Lm):
                m = eval_rcd_v02(Lm, z=0.50)
                if obj_name == "rcd_z050":
                    return m["rcd_1e3"], m
                return m["rcd_1e3"] + 5.0 * m["bal_1e3"], m

            cur_s, cur_m = score(L)
            init_d, _ = dag_max_depth(L)
            init_rcd, init_bal = cur_m["rcd_1e3"], cur_m["bal_1e3"]
            accepted = 0
            beta = 2.0  # inverse temperature

            for step in range(steps):
                # Propose toggling a random upper-triangular relation in C (preserves DAG order 0..N-1)
                i = int(rng.integers(0, N - 1))
                j = int(rng.integers(i + 1, N))
                L_prop = L.copy()
                if L_prop[i, j] > 0.5:
                    L_prop[i, j] = 0.0
                else:
                    L_prop[i, j] = 1.0
                # Re-project to Hasse diagram (transitive reduction of closure)
                C_prop = transitive_closure(L_prop)
                L_prop = hasse_diagram(C_prop)
                prop_s, prop_m = score(L_prop)
                ds = prop_s - cur_s
                if ds >= 0.0 or rng.random() < math.exp(beta * ds):
                    L, cur_s, cur_m = L_prop, prop_s, prop_m
                    accepted += 1

            end_d, end_f = dag_max_depth(L)
            final_depths.append(end_d)
            final_rcds.append(cur_m["rcd_1e3"])
            final_bals.append(cur_m["bal_1e3"])
            final_frac_deep.append(end_f)
            print(
                f"  [{obj_name}] seed={seed}: depth {init_d}->{end_d} (deep_frac={end_f:.2f}), "
                f"RCD {init_rcd:.3f}->{cur_m['rcd_1e3']:.3f}, Bal {init_bal:.3f}->{cur_m['bal_1e3']:.3f}, "
                f"acc={accepted}/{steps}"
            )
        print(
            f"  => SUMMARY [{obj_name}]: mean_depth={np.mean(final_depths):.1f}, "
            f"mean_deep_frac={np.mean(final_frac_deep):.2f}, mean_RCD={np.mean(final_rcds):.3f}, "
            f"mean_Bal={np.mean(final_bals):.3f}"
        )


if __name__ == "__main__":
    test1_large_n()
    test2_locality()
    test3_mc_kr_escape()
