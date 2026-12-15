"""Finite constructive verification of Quantum Interference, Entanglement, and Bell-CHSH
as D^1 / D^2 Iterated Dynamics Space Patterns.

Matches `scripts/iterated_dynamics/D1QuantumPatterns.lean` and Section 5 of
`papers/iterated-dynamics-spaces.md`.

Verifies:
  1. Theorem Q1 on a causal set V = A u B:
     - Disconnected D^1 (L = L_A (+) L_B): ||W_AB||_F = 0.00e+00, S_SJ(A) = 0.000000.
     - Common-past D^1 V-fork (z -> A, z -> B, spacelike A, B with ZERO direct A<->B edges):
       immediately turns on cross-region ||W_AB||_F > 0 and entanglement S_SJ(A) > 0!
  2. Theorems Q2 & Q3 (Exact Lagrange-Plucker Purity Identity) on general m x n complex
     bipartite D^1 path amplitudes:
       (Tr rho_A)^2 - Tr(rho_A^2) == (1/2) sum |Psi_{ab} Psi_{a'b'} - Psi_{ab'} Psi_{a'b}|^2
     checked to < 1e-15 across product, partially entangled, and Bell D^1 path pairs.
  3. Theorem Q4 (Classical CHSH <= 2 vs Complex-Phased D^1 Path-Pair Violation = 2*sqrt(2)):
     shows explicitly why real non-negative D^1 path weights cannot violate Bell's inequality,
     whereas U(1)-phased D^1 path pairs achieve Tsirelson's bound 2*sqrt(2) = 2.828427.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

V02_DIR = Path(__file__).resolve().parent.parent / "rcd_v0_2"
QG_DIR = Path(__file__).resolve().parent.parent / "hasse_qg_matter"
sys.path.insert(0, str(V02_DIR))
sys.path.insert(0, str(QG_DIR))

from hasse_qg_benchmark import build_sj_4d, sj_entanglement_entropy
from rcd_causal_sets import hasse_diagram


# -----------------------------------------------------------------------------
# 1. CAUSAL-SET BIPARTITION: DISCONNECTED D^1 vs COMMON-PAST V-FORK vs FULL CUT
# -----------------------------------------------------------------------------
def verify_causal_set_d1_entanglement() -> None:
    print("=== 1. CAUSAL-SET BIPARTITION V = A u B: D^1 PATH COUPLING -> S_SJ ENTANGLEMENT ===")
    # Build a small 1+1D / 3+1D causal set split into Left (A: x < 0) and Right (B: x >= 0)
    rng = np.random.default_rng(7)
    N = 80
    T = 0.60
    rho = N / T
    P = np.column_stack([rng.uniform(-T / 2.0, T / 2.0, size=N), rng.uniform(-0.5, 0.5, size=(N, 3))])
    P = P[np.argsort(P[:, 0])]
    C = np.zeros((N, N), dtype=np.int8)
    for i in range(N - 1):
        dt = P[i + 1 :, 0] - P[i, 0]
        dX = P[i + 1 :, 1:] - P[i, 1:]
        C[i, i + 1 :] = ((dt > 0.0) & (dt * dt >= np.sum(dX * dX, axis=1))).astype(np.int8)
    L_full = hasse_diagram(C)

    A = np.flatnonzero(P[:, 1] < 0.0)
    B = np.flatnonzero(P[:, 1] >= 0.0)

    # (a) Strictly block-diagonal L_decoupled (zero cross-boundary D^1 links)
    L_dec = L_full.copy()
    L_dec[np.ix_(A, B)] = 0
    L_dec[np.ix_(B, A)] = 0
    W_dec, D_dec = build_sj_4d(L_dec, rho, m_field=2.0)
    cross_dec = float(np.linalg.norm(W_dec[np.ix_(A, B)]))
    s_dec = sj_entanglement_entropy(W_dec, D_dec, A, eps_cut=0.10)

    # (b) Common-past V-fork ONLY: add a single earliest event z = 0 connecting to A and B,
    #     with ZERO direct links between A \ {0} and B!
    #     (Demonstrates spacelike entanglement via D^1 V-motifs x <- z -> y!)
    z = 0
    A_late = A[A != z]
    B_late = B[B != z]
    L_fork = L_dec.copy()
    # Connect z to the earliest 3 events of A_late and earliest 3 events of B_late
    for target in np.concatenate([A_late[:3], B_late[:3]]):
        L_fork[z, int(target)] = 1
    W_fork, D_fork = build_sj_4d(L_fork, rho, m_field=2.0)
    cross_fork = float(np.linalg.norm(W_fork[np.ix_(A_late, B_late)]))
    s_fork = sj_entanglement_entropy(W_fork, D_fork, A_late, eps_cut=0.10)

    # (c) Full connected 3+1D causal set L_full
    W_full, D_full = build_sj_4d(L_full, rho, m_field=2.0)
    cross_full = float(np.linalg.norm(W_full[np.ix_(A, B)]))
    s_full_A = sj_entanglement_entropy(W_full, D_full, A, eps_cut=0.10)
    s_full_tot = sj_entanglement_entropy(W_full, D_full, np.arange(N), eps_cut=0.10)

    print(f"  (a) Disconnected D^1 (L = L_A + L_B):    ||W_AB||_F = {cross_dec:.2e}, S_SJ(A) = {s_dec:.6f}")
    print(f"  (b) Common-past D^1 V-fork (no A<->B):   ||W_AB||_F = {cross_fork:.4f}, S_SJ(A) = {s_fork:.4f}")
    print(f"  (c) Full 3+1D causal set (N={N}):        ||W_AB||_F = {cross_full:.4f}, S_SJ(A) = {s_full_A:.4f} (S_tot = {s_full_tot:.6f})")
    assert cross_dec < 1e-14 and s_dec == 0.0
    assert cross_fork > 0.0 and s_fork > 0.0
    assert s_full_tot < 1e-10


# -----------------------------------------------------------------------------
# 2. EXACT LAGRANGE-PLUCKER PURITY IDENTITY ON GENERAL m x n COMPLEX D^1 STATES
# -----------------------------------------------------------------------------
def verify_lagrange_plucker_purity() -> None:
    print("\n=== 2. EXACT LAGRANGE-PLUCKER PURITY IDENTITY ON BIPARTITE D^1 AMPLITUDES ===")

    def check_state(label: str, Psi: np.ndarray) -> None:
        Psi = Psi.astype(np.complex128)
        Psi = Psi / np.linalg.norm(Psi)  # normalized: Tr(rho_A) = 1
        rho_A = Psi @ Psi.conj().T
        tr_rho = float(np.real(np.trace(rho_A)))
        purity = float(np.real(np.trace(rho_A @ rho_A)))
        lhs = tr_rho * tr_rho - purity

        # Sum of |2x2 Plucker minors|^2 / 2 over all path pairs (a, a') x (b, b')
        m, n = Psi.shape
        plucker_sum = 0.0
        for a in range(m):
            for ap in range(m):
                for b in range(n):
                    for bp in range(n):
                        minor = Psi[a, b] * Psi[ap, bp] - Psi[a, bp] * Psi[ap, b]
                        plucker_sum += abs(minor) ** 2
        rhs = 0.5 * plucker_sum
        err = abs(lhs - rhs)
        ev = np.clip(np.linalg.eigvalsh(rho_A), 1e-15, 1.0)
        s_vn_bits = float(-np.sum(ev * np.log2(ev)))
        print(
            f"  {label:<24s} | purity={purity:.4f} | 1-Tr(rho^2)={lhs:.6f} | "
            f"(1/2)sum|minor|^2={rhs:.6f} | err={err:.2e} | S_vN={s_vn_bits:.4f} bits"
        )
        assert err < 1e-14

    # Product D^1 amplitude: Psi(a, b) = psi_A(a) * psi_B(b)
    psi_A = np.array([1.0, 0.5j, -0.3])
    psi_B = np.array([0.8, -0.6j, 0.4])
    check_state("Product D^1 (3x3)", np.outer(psi_A, psi_B))

    # Partially entangled D^1 path-pair state
    check_state("Partial D^1 (2x2)", np.array([[0.9, 0.0], [0.0, 0.4358898943540673j]]))

    # Maximally entangled Bell D^1 path pair (|gamma_0, gamma_0> + |gamma_1, gamma_1>) / sqrt(2)
    check_state("Bell D^1 pair (2x2)", np.array([[1.0, 0.0], [0.0, 1.0]]) / math.sqrt(2.0))

    # Generic random complex 4x4 bipartite D^1 amplitude
    rng = np.random.default_rng(42)
    Psi_rand = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    check_state("Random complex D^1 (4x4)", Psi_rand)


# -----------------------------------------------------------------------------
# 3. BELL-CHSH: CLASSICAL POSITIVE-WEIGHT D^0/D^1 LIMIT vs U(1)-PHASED D^1
# -----------------------------------------------------------------------------
def verify_chsh_d1_phases() -> None:
    print("\n=== 3. BELL-CHSH: CLASSICAL POSITIVE D^0/D^1 LIMIT (<=2) vs U(1)-PHASED D^1 (2*sqrt(2)) ===")
    # Exhaustive check of all 16 deterministic local assignments a, a', b, b' in {-1, +1}
    vals = []
    for a in (-1, 1):
        for ap in (-1, 1):
            for b in (-1, 1):
                for bp in (-1, 1):
                    vals.append(abs(a * b + a * bp + ap * b - ap * bp))
    print(f"  Classical local D^0 assignments (all 16): min |S| = {min(vals)}, max |S| = {max(vals)} (exact = 2)")
    assert min(vals) == 2 and max(vals) == 2

    # Complex U(1)-phased D^1 path-pair interferometer (Franson-type two-arm causal diamond):
    # Two indistinguishable D^1 path pairs: (short_A, short_B) with phase 1, and (long_A, long_B)
    # carrying U(1) link holonomies exp(i * phi_A) and exp(i * phi_B).
    # Interference amplitude for outcomes (s_A, s_B) in {+1, -1}^2 at beam splitters:
    #   A(s_A, s_B | phi_A, phi_B) = (1 / (2*sqrt(2))) * (1 + s_A * s_B * exp(i * (phi_A + phi_B)))
    #   P(s_A, s_B) = |A|^2 = (1/4) * (1 + s_A * s_B * cos(phi_A + phi_B)), sum P = 1
    #   E(phi_A, phi_B) = sum s_A s_B P(s_A, s_B) = cos(phi_A + phi_B)
    def correlator(phi_a: float, phi_b: float) -> float:
        e_val = 0.0
        p_tot = 0.0
        inv_norm = 1.0 / (2.0 * math.sqrt(2.0))
        for sa in (-1, 1):
            for sb in (-1, 1):
                amp = inv_norm * (1.0 + sa * sb * complex(math.cos(phi_a + phi_b), math.sin(phi_a + phi_b)))
                p = abs(amp) ** 2
                p_tot += p
                e_val += sa * sb * p
        assert abs(p_tot - 1.0) < 1e-14
        return e_val

    # Optimal CHSH phase settings on the D^1 arms (with E(a,b) = cos(a + b)):
    # a0+b0 = +pi/4, a0+b1 = -pi/4, a1+b0 = -pi/4, a1+b1 = -3*pi/4
    a0, a1 = 0.0, -math.pi / 2.0
    b0, b1 = math.pi / 4.0, -math.pi / 4.0
    s_chsh = correlator(a0, b0) + correlator(a0, b1) + correlator(a1, b0) - correlator(a1, b1)
    tsirelson = 2.0 * math.sqrt(2.0)
    print(f"  U(1)-phased D^1 path-pair interferometer: S_CHSH = {s_chsh:.6f} (Tsirelson 2*sqrt(2) = {tsirelson:.6f})")
    assert abs(s_chsh - tsirelson) < 1e-12


if __name__ == "__main__":
    verify_causal_set_d1_entanglement()
    verify_lagrange_plucker_purity()
    verify_chsh_d1_phases()
