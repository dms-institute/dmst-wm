# DMSI Science — Lean 4 Verification Goals

A live, machine-checked catalogue of open Lean 4 proof goals for **DMSI Physics** (`RCD v0.2`, causal sets, discrete gauge/QFT) and **DMSI Mathematics** (**Differential Geometry × Positive Geometry × Dynamical Systems**).

All target files use **pure Lean 4 core** (zero Mathlib download required; each file compiles in `< 0.5s` with `lean`).

## How to Contribute (Humans or AI Agents)

1. Pick an open goal (`sorry`) from one of the tracks below.
2. Replace `sorry` with a complete proof (no `sorry`, no `admit`, no custom `axiom`s; do not alter theorem statements).
3. Verify locally:
   ```bash
   python3 lean_goals/check_goals.py
   ```
4. Open a PR on [`DMSI/dmst-wm`](https://git.dmsinstitute.org/DMSI/dmst-wm) (or [`dms-institute/dmst-wm`](https://github.com/dms-institute/dmst-wm)).

---

## Track 1: Physics (`lean_goals/PhysicsGoals.lean`) — 7 Goals

| ID | Level | Goal | Connection |
|---|---|---|---|
| `P1_nilpotent_resolvent_exact` | Warmup | `(1 - X) * ∑_{k=0}^{n-1} X^k = 1` for nilpotent `X^n = 0` | Cutoff-free `RCD v0.2` finiteness at `z = 1` |
| `P2_chain_zero_excess_branching` | Warmup | 1D chain interval count equals `depth - 1` | Exact vanishing of `RCD v0.2` on `1+0D` chains |
| `P3_height3_zero_deep_intervals` | Solid | No length-3 path in any 3-layer DAG | Exact `Bal ≡ 0` sealing `KR-3` & sparse `h=3` loophole |
| `P4_pauli_jordan_skew_hermitian` | Warmup | `(G_R - G_R†)† = -(G_R - G_R†)` | Sorkin–Johnston commutator Hermiticity |
| `P5_car_projector_idempotent` | Solid | `P_+ + P_- = 1, P_+ P_- = 0 ⟹ P_+^2 = P_+` | 3+1D Pauli-exclusive Dirac CAR vacuum |
| `P6_wilson_loop_gauge_covariance` | Solid | Local `g_i U_{ij} g_j^{-1}` conjugates closed loop holonomy | Non-Abelian `SU(N_c)` gauge invariance on causal sets |
| `P7_ricci_sign_monotone_int` | Research | First-order uniform diamond-scaling sign monotonicity | Gibbons–Solodukhin `R > 0` vs `R < 0` sign response |

---

## Track 2: Differential Geometry × Positive Geometry × Dynamical Systems (`lean_goals/DiffPosDynGoals.lean`) — 7 Goals

| ID | Level | Goal | Domains United |
|---|---|---|---|
| `M1_positive_cone_flow_invariance` | Warmup | Iterated flow invariance of `ℝ_{≥0}^n` under boundary-inward drift | Positive Geo × Dynamical Systems |
| `M2_simplex_flux_conservation` | Warmup | Pairwise flux conservation on the finite simplex | Positive Geo × Dynamical Systems |
| `M3_canonical_form_triangulation_additivity` | Solid | Cleared-denominator triangulation additivity of 1D canonical form `ω_[a,b]` | Positive Geometry |
| `M4_riemannian_gradient_lyapunov` | Solid | Strict Lyapunov descent `-⟨g, g⟩ < 0` off critical points of a Riemannian metric | Diff Geo × Dynamical Systems |
| `M5_lie_bracket_jacobi` | Research | Exact Jacobi identity `[X, [Y, Z]] + [Y, [Z, X]] + [Z, [X, Y]] = 0` | Diff Geo × Dynamical Systems |
| `M6_hilbert_projective_nonneg` | Solid | Hilbert projective cross-ratio non-negativity on the positive cone | Diff Geo × Positive Geometry |
| `M7_second_order_flow_sublevel_trap` | Research | Monotonic energy dissipation & sublevel-set trapping for coupled 1st/2nd-order flows | Diff Geo × Pos Geo × Dynamical Systems |
