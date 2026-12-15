"""RCD v0.2 Causal-Set Scaling Test (N = 128, 256, 512).

Vectorized computation of RC_ent and RC_wide on Lorentzian Minkowski Hasse
diagrams (1+1D, 2+1D, 3+1D) vs. 1+0D Chain, KR 3-layer poset, and Random ER-DAG,
estimating the empirical scaling exponent alpha in RC ~ N^alpha.
"""

from __future__ import annotations

import math
import numpy as np

from rcd_causal_sets import (
    build_chain,
    build_er_dag,
    build_kr_poset,
    hasse_diagram,
    minkowski_sprinkling,
    normalized_dag_adj,
    transitive_closure,
)


def rc_v02_fast(L: np.ndarray, z: float = 1.0) -> dict[str, float]:
    n = L.shape[0]
    I = np.eye(n)
    C = transitive_closure(L)
    A = normalized_dag_adj(L, mode="sym")
    G = np.linalg.solve(I - z * A, I)
    K = G - I - z * A
    K[L > 0.5] = 0.0
    np.fill_diagonal(K, 0.0)

    # Vectorized longest-path depth DP
    depth = np.full((n, n), -1, dtype=np.int16)
    L_bool = L > 0.5
    for i in range(n - 1, -1, -1):
        depth[i, i] = 0
        nbrs = np.flatnonzero(L_bool[i])
        if len(nbrs) > 0:
            sub = depth[nbrs]
            best = np.max(np.where(sub >= 0, sub + 1, -1), axis=0)
            depth[i] = np.maximum(depth[i], best)

    C_f = C.astype(np.float64)
    interval_size = C_f @ C_f

    # Vectorized spatial branching entropy per row i:
    # For fixed i, F[v, j] = G_strict[i, v] * G_strict[v, j]
    G_strict = G - I
    K_ent = np.zeros_like(K)
    for i in range(n):
        js = np.flatnonzero((L[i] < 0.5) & (depth[i] >= 2))
        if len(js) == 0:
            continue
        # Only intermediate nodes v with i < v < max(js) and G_strict[i, v] > 0
        vs = np.flatnonzero(G_strict[i] > 1e-15)
        if len(vs) == 0:
            continue
        F = G_strict[i, vs][:, None] * G_strict[np.ix_(vs, js)]  # (len(vs), len(js))
        tot = F.sum(axis=0)
        valid = tot > 1e-15
        if not np.any(valid):
            continue
        jv = js[valid]
        Fv = F[:, valid] / tot[valid][None, :]
        # Shannon entropy column-wise
        with np.errstate(divide="ignore", invalid="ignore"):
            H_int = -np.sum(np.where(Fv > 1e-15, Fv * np.log2(np.where(Fv > 1e-15, Fv, 1.0)), 0.0), axis=0)
        d_vec = np.maximum(1, depth[i, jv].astype(np.float64) - 1.0)
        H_spatial = np.maximum(0.0, H_int - np.log2(d_vec))
        K_ent[i, jv] = K[i, jv] * H_spatial

    # RC_wide: depth >= 3 and interval_size / (depth - 1) >= 2.0
    wide_mask = (L < 0.5) & (depth >= 3) & (interval_size >= 2.0 * np.maximum(1, depth - 1))
    K_wide = np.where(wide_mask, K, 0.0)
    np.fill_diagonal(K_wide, 0.0)

    def spec_score(M: np.ndarray) -> float:
        ev = np.maximum(np.linalg.eigvalsh(M.T @ M), 0.0)
        return float(np.sum(np.log2(1.0 + ev)))

    mean_k = max(float(L.sum()) / n, 1.0)
    height = int(depth.max()) + 1
    return {
        "mean_k": mean_k,
        "height": float(height),
        "rc_ent": spec_score(K_ent),
        "rc_ent_deg": spec_score(K_ent * math.sqrt(mean_k)),
        "rc_wide": spec_score(K_wide),
    }


def main() -> None:
    Ns = (128, 256, 512)
    names = [
        "1+0D Chain",
        "1+1D Minkowski",
        "2+1D Minkowski",
        "3+1D Minkowski",
        "KR 3-layer",
        "Random ER-DAG(0.15)",
    ]
    results: dict[str, dict[int, dict[str, float]]] = {name: {} for name in names}

    for N in Ns:
        print(f"\n=== RCD v0.2 SCALING (N = {N}, z = 1.0) ===")
        refs = [
            ("1+0D Chain", build_chain(N)),
            ("1+1D Minkowski", minkowski_sprinkling(N, 2, seed=7)),
            ("2+1D Minkowski", minkowski_sprinkling(N, 3, seed=7)),
            ("3+1D Minkowski", minkowski_sprinkling(N, 4, seed=7)),
            ("KR 3-layer", build_kr_poset(N, seed=7)),
            ("Random ER-DAG(0.15)", build_er_dag(N, p=0.15, seed=7)),
        ]
        print(f"  {'Causal Set':<20} | {'<k>':>5} | {'h':>3} | {'RC_ent':>8} | {'RC_ent*√k':>9} | {'RC_wide':>8}")
        print("  " + "-" * 66)
        for name, L in refs:
            m = rc_v02_fast(L, z=1.0)
            results[name][N] = m
            print(
                f"  {name:<20} | {m['mean_k']:>5.2f} | {m['height']:>3.0f} | "
                f"{m['rc_ent']:>8.3f} | {m['rc_ent_deg']:>9.3f} | {m['rc_wide']:>8.3f}"
            )

    print("\n=== EMPIRICAL SCALING EXPONENTS alpha (N = 128 -> 512, RC ~ N^alpha) ===")
    print(f"  {'Causal Set':<20} | {'alpha(RC_ent)':>13} | {'alpha(RC_ent*√k)':>16} | {'alpha(RC_wide)':>14}")
    print("  " + "-" * 72)
    for name in names:
        def exp_fit(key: str) -> str:
            v1, v2 = results[name][128][key], results[name][512][key]
            if v1 <= 1e-9 or v2 <= 1e-9:
                return "    0.000"
            return f"{math.log(v2 / v1) / math.log(512 / 128):>+9.3f}"

        print(
            f"  {name:<20} | {exp_fit('rc_ent'):>13} | {exp_fit('rc_ent_deg'):>16} | {exp_fit('rc_wide'):>14}"
        )


if __name__ == "__main__":
    main()
