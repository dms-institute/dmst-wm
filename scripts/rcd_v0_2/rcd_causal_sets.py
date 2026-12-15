"""Directed Causal Sets (DAGs) under Cutoff-Free Flux-Conserving Resolvent RCD.

Tests:
  1. Reference Lorentzian causal sets (Hasse diagrams of Poisson sprinklings in
     Minkowski causal diamonds M^{1+1}, M^{2+1}, M^{3+1}, M^{4+1}) vs.
     1D chain, Kleitman-Rothschild (KR) 3-layer poset, and Random ER-DAG (N=48).
  2. Simulated annealing of weakly-connected DAGs (N=36) from both Random ER-DAG
     and KR 3-layer initial states under K_res(z) = (I - z A)^{-1} - I - z A,
     measuring Myrheim-Meyer dimension d_MM, height (proper time), and degree.
"""

from __future__ import annotations

import math
from collections import deque
import numpy as np


def normalized_dag_adj(L: np.ndarray, mode: str = "sym") -> np.ndarray:
    """Flux-conserving normalization of a directed adjacency matrix L (i -> j)."""
    out_deg = L.sum(axis=1)
    in_deg = L.sum(axis=0)
    if mode == "sym":
        inv_out = np.where(out_deg > 0, 1.0 / np.sqrt(np.where(out_deg > 0, out_deg, 1.0)), 0.0)
        inv_in = np.where(in_deg > 0, 1.0 / np.sqrt(np.where(in_deg > 0, in_deg, 1.0)), 0.0)
        return inv_out[:, None] * L * inv_in[None, :]
    elif mode == "row":
        inv_out = np.where(out_deg > 0, 1.0 / np.where(out_deg > 0, out_deg, 1.0), 0.0)
        return inv_out[:, None] * L
    raise ValueError(mode)


def rc_dag_resolvent(L: np.ndarray, z: float = 0.85, mode: str = "sym") -> float:
    """Cutoff-free indirect causal propagator on a DAG:
    K_res(z) = (I - z A)^{-1} - I - z A = sum_{tau>=2} z^tau A^tau.
    Direct links (L > 0.5) are masked out; score = sum log2(1 + sigma_i^2).
    """
    n = L.shape[0]
    A = normalized_dag_adj(L, mode=mode)
    I = np.eye(n)
    K = np.linalg.solve(I - z * A, I) - I - z * A
    K[L > 0.5] = 0.0
    np.fill_diagonal(K, 0.0)
    ev = np.maximum(np.linalg.eigvalsh(K.T @ K), 0.0)
    return float(np.sum(np.log2(1.0 + ev)))


def transitive_closure(L: np.ndarray) -> np.ndarray:
    """Reachability matrix C (strictly upper triangular for topo-sorted DAG)."""
    n = L.shape[0]
    C = (L > 0.5).astype(np.int8)
    # Warshall in topological order (L is strictly upper triangular)
    for k in range(n):
        col = C[:, k]
        row = C[k, :]
        if col.any() and row.any():
            C |= np.outer(col, row).astype(np.int8)
    np.fill_diagonal(C, 0)
    return C


def hasse_diagram(C: np.ndarray) -> np.ndarray:
    """Transitive reduction (direct causal links only) of a strict poset C."""
    C_bool = C > 0
    two_step = (C_bool.astype(np.int32) @ C_bool.astype(np.int32)) > 0
    return (C_bool & (~two_step)).astype(float)


def minkowski_sprinkling(n: int, dim: int, seed: int = 7) -> np.ndarray:
    """Poisson sprinkling of n events in a d-dimensional Minkowski causal diamond
    (1 time + (dim-1) space dimensions), sorted by time, returning Hasse links L.
    """
    rng = np.random.default_rng(seed)
    pts = []
    # Sample uniformly inside the causal diamond |t| + ||x|| <= 1
    while len(pts) < n:
        t = rng.uniform(-1.0, 1.0)
        if dim == 1:
            pts.append(np.array([t]))
            continue
        x = rng.uniform(-1.0, 1.0, size=dim - 1)
        if abs(t) + float(np.linalg.norm(x)) <= 1.0:
            pts.append(np.concatenate([[t], x]))
    P = np.array(pts)
    P = P[np.argsort(P[:, 0])]  # topological time order
    C = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        dt = P[i + 1 :, 0] - P[i, 0]
        if dim == 1:
            dx = np.zeros_like(dt)
        else:
            dx = np.linalg.norm(P[i + 1 :, 1:] - P[i, 1:], axis=1)
        C[i, i + 1 :] = (dt >= dx).astype(np.int8)
    return hasse_diagram(C)


def build_kr_poset(n: int, seed: int = 7) -> np.ndarray:
    """Kleitman-Rothschild 3-layer poset (n/4, n/2, n/4), edge prob 0.5 between adjacent layers."""
    rng = np.random.default_rng(seed)
    n1 = n // 4
    n2 = n // 2
    n3 = n - n1 - n2
    L = np.zeros((n, n), dtype=float)
    for i in range(n1):
        for j in range(n1, n1 + n2):
            if rng.random() < 0.5:
                L[i, j] = 1.0
    for i in range(n1, n1 + n2):
        for j in range(n1 + n2, n):
            if rng.random() < 0.5:
                L[i, j] = 1.0
    return L


def build_er_dag(n: int, p: float = 0.2, seed: int = 7) -> np.ndarray:
    rng = np.random.default_rng(seed)
    L = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            if rng.random() < p:
                L[i, j] = 1.0
    return L


def build_chain(n: int) -> np.ndarray:
    L = np.zeros((n, n), dtype=float)
    for i in range(n - 1):
        L[i, i + 1] = 1.0
    return L


def myrheim_meyer_dim(R: float) -> float:
    """Invert R(d) = Gamma(d+1) Gamma(d/2) / (4 Gamma(3d/2)) for d in [1, 20]."""
    if R <= 0.0:
        return math.nan
    if R >= 0.9999:
        return 1.0

    def f(d: float) -> float:
        return math.exp(
            math.lgamma(d + 1.0) + math.lgamma(0.5 * d) - math.log(4.0) - math.lgamma(1.5 * d)
        )

    lo, hi = 1.0, 20.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if f(mid) > R:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def dag_stats(L: np.ndarray) -> dict[str, float]:
    n = L.shape[0]
    C = transitive_closure(L)
    n_links = float(L.sum())
    n_rels = float(C.sum())
    R = 2.0 * n_rels / (n * (n - 1))
    d_mm = myrheim_meyer_dim(R)
    # Longest chain (height = max proper time) via DP in topological order
    dp = np.ones(n, dtype=int)
    for i in range(n):
        for j in np.flatnonzero(L[i]):
            if dp[i] + 1 > dp[j]:
                dp[j] = dp[i] + 1
    height = int(dp.max())
    # Fraction of edges that are transitive shortcuts (non-Hasse)
    H = hasse_diagram(C)
    redundant_frac = 1.0 - float(H.sum()) / max(n_links, 1.0)
    return {
        "mean_out": n_links / n,
        "R": R,
        "d_mm": d_mm,
        "height": float(height),
        "red_edge": redundant_frac,
    }


def is_weakly_connected(L: np.ndarray) -> bool:
    n = L.shape[0]
    U = (L + L.T) > 0.5
    q, vis = deque([0]), {0}
    while q:
        u = q.popleft()
        for v in np.flatnonzero(U[u]):
            vi = int(v)
            if vi not in vis:
                vis.add(vi)
                q.append(vi)
    return len(vis) == n


def anneal_dag(
    L0: np.ndarray,
    z: float = 0.85,
    mode: str = "sym",
    beta_max: float = 1500.0,
    steps: int = 4000,
    seed: int = 42,
) -> tuple[np.ndarray, float]:
    """Anneal a strictly upper-triangular weakly-connected DAG under rc_dag_resolvent."""
    rng = np.random.default_rng(seed)
    L = L0.copy()
    n = L.shape[0]
    rc = rc_dag_resolvent(L, z=z, mode=mode)
    for step in range(steps):
        frac = step / max(steps - 1, 1)
        beta = 20.0 * ((beta_max / 20.0) ** frac)
        i = int(rng.integers(0, n - 1))
        j = int(rng.integers(i + 1, n))
        old = L[i, j]
        L[i, j] = 1.0 - old
        if old == 1.0 and not is_weakly_connected(L):
            L[i, j] = old
            continue
        rc_n = rc_dag_resolvent(L, z=z, mode=mode)
        dS = beta * (rc_n - rc)
        if dS >= 0.0 or rng.random() < math.exp(max(dS, -50.0)):
            rc = rc_n
        else:
            L[i, j] = old
    return L, rc


def main() -> None:
    N = 48
    print(f"=== PART 1: LORENTZIAN CAUSAL SETS vs NON-MANIFOLD DAGs (N = {N}, sym flux-conserving) ===")
    refs = [
        ("1+0D Chain", build_chain(N)),
        ("1+1D Minkowski (Hasse)", minkowski_sprinkling(N, 2, seed=7)),
        ("2+1D Minkowski (Hasse)", minkowski_sprinkling(N, 3, seed=7)),
        ("3+1D Minkowski (Hasse)", minkowski_sprinkling(N, 4, seed=7)),
        ("4+1D Minkowski (Hasse)", minkowski_sprinkling(N, 5, seed=7)),
        ("KR 3-layer poset", build_kr_poset(N, seed=7)),
        ("Random ER-DAG(0.2)", build_er_dag(N, p=0.2, seed=7)),
    ]
    print(
        f"  {'Causal Set (N=48)':<24} | {'<k_out>':>7} | {'R':>5} | {'d_MM':>5} | {'h':>3} | "
        f"{'RC(.5)':>7} | {'RC(.85)':>7} | {'RC(1.0)':>7}"
    )
    print("  " + "-" * 86)
    for name, L in refs:
        st = dag_stats(L)
        r5 = rc_dag_resolvent(L, z=0.5, mode="sym")
        r85 = rc_dag_resolvent(L, z=0.85, mode="sym")
        r10 = rc_dag_resolvent(L, z=1.0, mode="sym")
        print(
            f"  {name:<24} | {st['mean_out']:>7.2f} | {st['R']:>5.3f} | {st['d_mm']:>5.2f} | "
            f"{st['height']:>3.0f} | {r5:>7.3f} | {r85:>7.3f} | {r10:>7.3f}"
        )

    print(f"\n=== PART 2: SAME REFERENCE SET UNDER ROW-STOCHASTIC NORMALIZATION (N = {N}) ===")
    print(
        f"  {'Causal Set (N=48)':<24} | {'<k_out>':>7} | {'d_MM':>5} | "
        f"{'RC(.5)':>7} | {'RC(.85)':>7} | {'RC(1.0)':>7}"
    )
    print("  " + "-" * 72)
    for name, L in refs:
        st = dag_stats(L)
        r5 = rc_dag_resolvent(L, z=0.5, mode="row")
        r85 = rc_dag_resolvent(L, z=0.85, mode="row")
        r10 = rc_dag_resolvent(L, z=1.0, mode="row")
        print(
            f"  {name:<24} | {st['mean_out']:>7.2f} | {st['d_mm']:>5.2f} | "
            f"{r5:>7.3f} | {r85:>7.3f} | {r10:>7.3f}"
        )

    print("\n=== PART 3: ANNEALING DAGs FROM KR 3-LAYER & ER-DAG (N = 36, sym, z = 0.85 & 1.0) ===")
    N_a = 36
    inits = [
        ("KR 3-layer", build_kr_poset(N_a, seed=11)),
        ("ER-DAG(0.2)", build_er_dag(N_a, p=0.2, seed=11)),
    ]
    print(
        f"  {'Init -> z':<18} | {'<k_out>':>7} | {'R':>5} | {'d_MM':>5} | {'h':>3} | {'red%':>5} | {'RC_init':>7} -> {'RC_end':>7}"
    )
    print("  " + "-" * 80)
    for iname, L0 in inits:
        for z in (0.85, 1.0):
            rc0 = rc_dag_resolvent(L0, z=z, mode="sym")
            Lf, rcf = anneal_dag(L0, z=z, mode="sym", beta_max=1500.0, steps=4000, seed=42)
            st = dag_stats(Lf)
            print(
                f"  {iname + f' z={z}':<18} | {st['mean_out']:>7.2f} | {st['R']:>5.3f} | "
                f"{st['d_mm']:>5.2f} | {st['height']:>3.0f} | {100*st['red_edge']:>4.1f}% | "
                f"{rc0:>7.3f} -> {rcf:>7.3f}"
            )


if __name__ == "__main__":
    main()
