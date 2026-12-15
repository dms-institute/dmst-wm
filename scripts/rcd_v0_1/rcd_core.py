"""Reference implementation of Relational Causal Density (RCD v0.1).

Given a candidate spacetime tube S with N spatial cells, indirect interventional
response matrices K_S^ind(tau) for lags tau = 2..lmax, and direct 1-step operator
K_direct:

    G_S  = sum_{tau=2}^{lmax} (1 / tau^4) * K_S^ind(tau)^T @ K_S^ind(tau)
    RC   = log2 det(I + G_S) = sum_i log2(1 + sigma_i^2)        [bits]
    |S|  = N + ||K_direct_offdiag||_F^2                         [unified budget]
    RCD  = RC / |S|                                             [bits / budget]

On unweighted 0/1 directed graphs, ||K_direct||_F^2 == |E|, so |S| = N + |E|.
"""

from __future__ import annotations

import math
import numpy as np


def rcd_v01(
    K_list: list[np.ndarray],
    K_direct: np.ndarray | None = None,
    direct_mask: np.ndarray | None = None,
    denom: float | None = None,
    lags: list[int] | None = None,
    exclude_self: bool = True,
) -> tuple[float, float, float, float]:
    """Compute (RC, RCD, denom, eff_rank) for a spacetime tube S.

    Args:
        K_list: list of interventional response matrices K(tau) for tau in lags.
        K_direct: direct 1-step operator for unified denominator |S| = N + ||K_direct||_F^2.
                  If omitted and denom is None, falls back to denom = N.
        direct_mask: boolean mask [y, x] of direct 1-step linked pairs to zero out.
        denom: optional explicit denominator override.
        lags: lag values corresponding to K_list (default: 2, 3, ..., len(K_list)+1).
        exclude_self: zero diagonal entries (x == y) before computing G_S and ||K_direct||_F^2.

    Returns:
        (rc_bits, rcd, used_denom, eff_rank)
    """
    n = K_list[0].shape[0]
    if lags is None:
        lags = list(range(2, 2 + len(K_list)))

    G = np.zeros((n, n), dtype=float)
    for tau, K in zip(lags, K_list):
        K_ind = np.asarray(K, dtype=float).copy()
        if direct_mask is not None:
            K_ind[direct_mask] = 0.0
        if exclude_self:
            np.fill_diagonal(K_ind, 0.0)
        w = 1.0 / (tau ** 2)
        G += (w ** 2) * (K_ind.T @ K_ind)

    eigvals = np.maximum(np.linalg.eigvalsh(G), 0.0)
    rc = float(np.sum(np.log2(1.0 + eigvals)))

    if denom is None:
        if K_direct is not None:
            Kd = np.asarray(K_direct, dtype=float).copy()
            if exclude_self:
                np.fill_diagonal(Kd, 0.0)
            denom = float(n) + float(np.sum(Kd ** 2))
        else:
            denom = float(n)

    rcd = rc / denom if denom > 0.0 else 0.0
    s_sum = float(eigvals.sum())
    eff_rank = (s_sum ** 2) / (float(np.sum(eigvals ** 2)) + 1e-18) if s_sum > 1e-18 else 0.0
    return rc, rcd, float(denom), eff_rank


def powers_from_step(A: np.ndarray, lmax: int = 6) -> tuple[list[np.ndarray], np.ndarray]:
    """Build walk response matrices K(tau) = A^tau for tau = 2..lmax and undirected direct mask."""
    dmask = (np.abs(A) > 1e-12) | (np.abs(A.T) > 1e-12)
    K_list = []
    cur = A.copy()
    for _ in range(2, lmax + 1):
        cur = cur @ A
        K_list.append(cur.copy())
    return K_list, dmask


def non_backtracking_powers(A: np.ndarray, lmax: int = 6) -> tuple[list[np.ndarray], np.ndarray]:
    """Exact directed non-backtracking walk matrices (forbids immediate u -> v -> u reversals)."""
    n = A.shape[0]
    edges = [(u, v) for u in range(n) for v in range(n) if abs(A[v, u]) > 1e-12 and u != v]
    m = len(edges)
    dmask = (np.abs(A) > 1e-12) | (np.abs(A.T) > 1e-12)
    if m == 0:
        return [np.zeros((n, n)) for _ in range(2, lmax + 1)], dmask

    B = np.zeros((m, m), dtype=float)
    by_src: dict[int, list[int]] = {}
    for idx, (u, v) in enumerate(edges):
        by_src.setdefault(u, []).append(idx)
    for idx1, (u, v) in enumerate(edges):
        for idx2 in by_src.get(v, []):
            _, w = edges[idx2]
            if w != u:
                B[idx2, idx1] = A[w, v]

    S_in = np.zeros((m, n), dtype=float)
    S_out = np.zeros((n, m), dtype=float)
    for idx, (u, v) in enumerate(edges):
        S_in[idx, u] = A[v, u]
        S_out[v, idx] = 1.0

    K_list = []
    cur = B @ S_in
    for _ in range(2, lmax + 1):
        K_list.append(S_out @ cur)
        cur = B @ cur
    return K_list, dmask


def estimate_step_operator_ridge(
    X: np.ndarray,
    lam: float = 1e-2,
    thresh_sigma: float = 3.0,
    use_diff: bool = False,
) -> np.ndarray:
    """Observational estimator of 1-step operator A_hat from passive time-series X[t, i]."""
    if use_diff:
        Z = X - X.mean(axis=0, keepdims=True)
        std = Z.std(axis=0, keepdims=True)
        Z = np.where(std > 1e-9, Z / np.where(std > 1e-9, std, 1.0), 0.0)
        seq = np.diff(Z, axis=0)
    else:
        seq = X
    X0, X1 = seq[:-1], seq[1:]
    n = X.shape[1]
    A_hat = (X1.T @ X0) @ np.linalg.inv(X0.T @ X0 + lam * np.eye(n))
    thresh = thresh_sigma / math.sqrt(max(len(X0), 1))
    A_clean = np.where(np.abs(A_hat) > thresh, A_hat, 0.0)
    return A_clean
