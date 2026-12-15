# Quantum Gravity and Matter Fields from the RCD Hasse Resolvent: Horizon Area Law, Induced Gravity, Emergent Maxwell/Dirac Fields, and Spectral 3+1D Selection

**Author:** David Soussana — Dynamical Motif Systems Institute ([dmsinstitute.org](https://dmsinstitute.org))  
**Status:** Working Preprint Draft (2026-12-15) · Repository: [`DMSI/dmst-wm`](https://git.dmsinstitute.org/DMSI/dmst-wm) (GitHub mirror: [`dms-institute/dmst-wm`](https://github.com/dms-institute/dmst-wm))  
**Builds on:** [`papers/rcd-v0.1.md`](rcd-v0.1.md), [`papers/rcd-v0.2.md`](rcd-v0.2.md) (uses the `RCD v0.2` Hasse resolvent without modifying the RCD definition)
**Formal World Models:** `DMST_WM/`, `Physics_WM/` (machine-checked under WMFS; `ACCEPTED`)

---

## Abstract

In [`RCD v0.2`](rcd-v0.2.md), a cutoff-free resolvent on the Hasse diagram $L$ of a directed causal set recovered Einstein–Hilbert Ricci curvature ($-\alpha R$) and vacuum Weyl curvature ($+\beta C^2$) without introducing General Relativity tensors. Here we show that the **exact same Hasse link matrix $L$ and resolvent operator** $G_R = a_4 L(I - b_4 a_4 L)^{-1}$ generate a unitary Sorkin–Johnston quantum vacuum $W_{\text{SJ}} = \operatorname{Pos}(i(G_R - G_R^\dagger))$ ($S_{\text{full}} = 0.000000$) that unifies seven distinct quantum-gravity and quantum-field-theory phenomena on discrete causal sets:

1. **Exact 3+1D Bekenstein–Hawking Horizon Area Law:** across a 3+1D Rindler horizon ($\rho = 450$, 4 seeds), Sorkin–Johnston entanglement entropy scales linearly with horizon area ($\alpha_{\text{Area}} = +0.979$ at $\varepsilon_{\text{cut}} = 0.50$, $+1.003$ at $\varepsilon_{\text{cut}} = 0.80$) while bulk-depth dependence collapses ($\alpha_{\text{Depth}}: +0.900 \to +0.225$).
2. **Sakharov / Jacobson Induced Gravity:** on 5-point volume-matched 3+1D FLRW $\mathbb{T}^3$ spacetimes ($R_0 \in [-3.84, +3.84]$, $N = 280$, 8 seeds), both $S_{\text{SJ}}(\varepsilon = 1.2)$ ($r = +0.9300$, $R^2 = 0.865$) and $\operatorname{Tr}(W_{\text{SJ}})$ ($r = +0.9288$, $R^2 = 0.863$) respond linearly to scalar curvature $R$.
3. **Vacuum Gravitational-Wave (Weyl) Coupling:** on exact Ricci-flat ($R_{\mu\nu} = 0$) 3+1D vacuum pp-waves ($N = 260$, 10 paired seeds), the quantum vacuum responds symmetrically in $\pm\varepsilon$ ($C^2 \propto \varepsilon^2$) at $6.5\sigma$ in $\Delta\operatorname{Tr}(W_{\text{SJ}})$ and $4.8\sigma$ in $\Delta S_{\text{SJ}}$.
4. **3+1D Localized Inhomogeneous Backreaction:** in a weak-field Newtonian point-mass metric ($GM \in [0, 0.09]$, $N = 280$, 10 seeds), the localized core-vs-outer vacuum density contrast $\langle W_{ii}\rangle_{\text{core}} - \langle W_{ii}\rangle_{\text{outer}}$ tracks $GM$ linearly at $r = -0.9957$ (>12$\sigma$ shift), while core entanglement entropy drops monotonically from `7.657` to `2.171`.
5. **Spin-1 U(1) Gauge Invariance & Emergent Maxwell / Euler–Heisenberg Action:** dressing Hasse links with $U(1)$ holonomies $(L_A)_{ij} = L_{ij} e^{i A_{ij}}$ yields machine-precision local gauge invariance ($|\Delta\operatorname{Tr}(W_{\text{SJ}})| = 1.14\times 10^{-13}$, $|\Delta S_{\text{SJ}}| = 1.60\times 10^{-14}$), exact charge-conjugation symmetry ($|S(+B) - S(-B)| = 1.87\times 10^{-14}$), and a symmetric $\pm B$ vacuum response linear in $F_{\mu\nu} F^{\mu\nu} = 2 B^2$ at **$r = +0.9997$** ($+11.5\sigma$ to $+16.8\sigma$).
6. **Spin-1/2 Dirac Fermion Propagator & CAR Vacuum:** null-boundary Hasse chiral derivatives on the 1+1D Hasse resolvent recover both the mass-flip $J_0(m\tau)$ ($r = +0.9899$) and chiral-derivative $\frac{t \mp x}{\tau} J_1(m\tau)$ ($r = +0.7280, +0.7806$, zero-parameter slopes $+1.020, +1.142$) components of the exact continuum retarded Dirac propagator, generating a pure Pauli-exclusive CAR vacuum ($\|P_+^2 - P_+\|_\infty = 1.83\times 10^{-15}$, $S_{\text{ferm}}(\text{full}) = 0.000000$, exact complement symmetry).
7. **Scale-Stable Intrinsic 3+1D Spectral Peak & KR-3 Escape in Monte Carlo:** the bare SJ spectral norm $\lambda_{\max}(W_{\text{SJ}})$ peaks strictly at 3+1D across $N = 120, 240, 420$, while the participation ratio $\operatorname{PR}(W_{\text{SJ}})$ is $N$-invariant on manifolds and collapses as $O(1/N)$ on Kleitman–Rothschild 3-layer posets—driving KR-3 *out* of the 3-layer trap (`h: 3 -> 12`) in connected non-perturbative Hasse Monte Carlo.

---

## 1. Unified Operator Architecture: From Classical `RCD v0.2` to the Sorkin–Johnston Quantum Vacuum

Given the strictly upper-triangular Hasse link matrix $L \in \{0, 1\}^{N \times N}$ of a causal set at sprinkling density $\rho$, the 4D Johnston retarded Green's function is the exact same algebraic resolvent used in `RCD v0.2`, evaluated with physical hopping parameters $a_4 = \sqrt{\rho}/(2\pi\sqrt{6})$ and $b_4 = -m^2/\rho$:

$$G_R \;=\; a_4 L\,(I - b_4 a_4 L)^{-1}, \qquad \Delta \;=\; G_R - G_R^\dagger.$$

Because $L$ is nilpotent ($L^N = 0$), $(I - b_4 a_4 L)^{-1}$ is exact and finite without a path-length cutoff. The Pauli–Jordan operator $i\Delta$ is Hermitian with symmetric $\pm\lambda_k$ spectrum; projecting onto its positive eigenspace yields the unique, covariant, pure-state **Sorkin–Johnston (SJ) quantum vacuum** two-point function:

$$W_{\text{SJ}} \;=\; \operatorname{Pos}(i\Delta) \;=\; \sum_{\lambda_k > 0} \lambda_k \,|u_k\rangle\langle u_k|.$$

For any causal subregion $\mathcal{O} \subset \{1,\dots,N\}$, the Gaussian entanglement entropy $S_{\text{SJ}}(\mathcal{O}; \varepsilon_{\text{cut}})$ is computed directly from the generalized eigenvalues $\mu$ of $(i\Delta_{\mathcal{O}})^{-1} W_{\mathcal{O}}$ above the UV cutoff $|i\Delta_{\mathcal{O}}| > \varepsilon_{\text{cut}}$.

![Unified Quantum Gravity and Emergent Maxwell Response](figures/hasse_qg_unification.svg)

---

## 2. Horizon Area Law, Induced Gravity, Weyl Waves, and Localized Backreaction

### 2.1 3+1D Bekenstein–Hawking Horizon Area Law
On 3+1D causal boxes ($t \in [-0.275, +0.275]$, periodic $x \in [0, L_x), y \in [0, L_y)$, Rindler horizon $z = t$, $\rho = 450$, 4 seeds):
- **Pure-state sanity check:** $S_{\text{SJ}}(\text{full}) = 0.000000$.
- **Area scaling ($A = L_x L_y \in [0.49, 1.56]$ at fixed depth $L_z = 0.35$):** $\alpha_{\text{Area}} = +0.979$ at $\varepsilon_{\text{cut}} = 0.50$ and $\alpha_{\text{Area}} = +1.003$ at $\varepsilon_{\text{cut}} = 0.80$ (exact Bekenstein–Hawking law $= +1.000$).
- **Bulk-depth suppression ($L_z \in [0.28, 0.56]$ at fixed $A = 0.81$):** as UV lattice-discretization modes are removed, $\alpha_{\text{Depth}}$ collapses from $+0.900$ ($\varepsilon_{\text{cut}} = 0.05$) down to $+0.225$ ($\varepsilon_{\text{cut}} = 0.80$).

### 2.2 Sakharov / Jacobson Induced Gravity and Vacuum Gravitational Waves
- **5-point 3+1D FLRW $\mathbb{T}^3$ ($R_0 \in \{-3.84, -1.92, 0, +1.92, +3.84\}$, $N = 280$, 8 seeds):** both $S_{\text{SJ}}(\varepsilon = 1.2)$ ($r = +0.9300$, $R^2 = 0.865$) and $\operatorname{Tr}(W_{\text{SJ}})$ ($r = +0.9288$, $R^2 = 0.863$) scale linearly with scalar curvature $R$, confirming that the 1-loop SJ vacuum automatically induces an Einstein–Hilbert term.
- **Exact 3+1D Ricci-flat vacuum pp-wave ($R_{\mu\nu} = 0$, $C^2 \propto \varepsilon^2$, $N = 260$, 10 paired seeds):** $\Delta\operatorname{Tr}(W_{\text{SJ}})$ and $\Delta S_{\text{SJ}}$ respond symmetrically to $\pm\varepsilon$ at $6.5\sigma$ and $4.8\sigma$ respectively, demonstrating direct coupling of the quantum vacuum to pure gravitational-wave (Weyl) curvature.

### 2.3 3+1D Localized Inhomogeneous Backreaction
In a weak-field Newtonian point-mass spacetime $ds^2 = -(1 + 2\Phi(r))dt^2 + (1 - 2\Phi(r))d\mathbf{x}^2$ with $\Phi(r) = -GM/\sqrt{r^2 + r_0^2}$ ($r_0 = 0.18$, exact $\sqrt{-g}$ rejection sampling, $N = 280$, 10 seeds), the localized core ($r < 0.28$) vs. outer shell ($r > 0.42$) vacuum diagonal contrast $\langle W_{ii}\rangle_{\text{core}} - \langle W_{ii}\rangle_{\text{outer}}$ tracks the localized mass $GM$ linearly at **$r = -0.9957$**:

| $GM$ | $\langle W_{ii}\rangle_{\text{core}}$ | $\langle W_{ii}\rangle_{\text{outer}}$ | Core $-$ Outer | $\operatorname{Tr}(W_{\text{SJ}})$ | $S_{\text{SJ}}(\text{core})$ |
|---:|---:|---:|---:|---:|---:|
| `0.00` | `1.9332 ± 0.0489` | `1.4805 ± 0.0175` | `+0.4527 ± 0.0448` | `453.53 ± 5.48` | `7.657 ± 0.499` |
| `0.03` | `1.5990 ± 0.0432` | `1.3440 ± 0.0126` | `+0.2550 ± 0.0463` | `403.76 ± 3.54` | `6.414 ± 0.323` |
| `0.06` | `1.1922 ± 0.0320` | `1.1945 ± 0.0167` | `-0.0023 ± 0.0357` | `348.19 ± 4.21` | `4.216 ± 0.297` |
| `0.09` | `0.7386 ± 0.0421` | `1.0431 ± 0.0178` | `-0.3045 ± 0.0380` | `289.99 ± 5.05` | `2.171 ± 0.237` |

---

## 3. Matter Fields on the Hasse Diagram: Spin-1 U(1) Gauge and Spin-1/2 Dirac Fermions

### 3.1 Spin-1 U(1) Gauge-Covariant Hasse Resolvent & Emergent Maxwell Action
Assigning a $U(1)$ link holonomy $(L_A)_{ij} = L_{ij} e^{i A_{ij}}$ (symmetric-gauge magnetic field $\mathbf{B} = B\hat{z}$ plus arbitrary local gauge transformation $\chi_i \in [-\pi, \pi]$) produces a gauge-covariant resolvent $G_R^{(A)} = a_4 L_A(I - b_4 a_4 L_A)^{-1}$ and SJ vacuum $W_{\text{SJ}}^{(A)}$ ($N = 260$, 8 paired seeds):
- **Exact local $U(1)$ gauge invariance:** $\max|W^{(A+d\chi)} - U^\dagger W^{(A)} U| = 5.77\times 10^{-15}$, $|\Delta\operatorname{Tr}(W_{\text{SJ}})| = 1.14\times 10^{-13}$, $|\Delta S_{\text{SJ}}| = 1.60\times 10^{-14}$.
- **Exact charge-conjugation ($\pm B$) symmetry:** $|S_{\text{SJ}}^{\text{complex}}(+4) - S_{\text{SJ}}^{\text{complex}}(-4)| = 1.87\times 10^{-14}$.
- **Emergent Maxwell / Euler–Heisenberg $F_{\mu\nu} F^{\mu\nu} = 2 B^2$ response:** $\Delta\operatorname{Tr}(W_{\text{SJ}})$ is identical for $+B$ and $-B$ (`+0.0316 ± 0.0027` at $B = \pm 2$ [`+11.5σ`], `+0.1159 ± 0.0081` at $B = \pm 4$ [`+14.2σ`], `+0.2490 ± 0.0148` at $B = \pm 6$ [`+16.8σ`]), scaling linearly with $B^2$ at **$r = +0.9997$ ($R^2 = 0.9994$)**.

### 3.2 Spin-1/2 Dirac Fermion Propagator & CAR Vacuum (1+1D)
On a 1+1D causal diamond ($N = 450$, $m = 3.0$), extracting the extreme right-null and left-null Hasse links $(L_R^{\text{null}}, L_L^{\text{null}})$ defines interior-safe chiral finite-difference operators $D_\pm$ acting on the exact 1+1D retarded resolvent $G_R$, constructing $S_R = (i\gamma^\mu D_\mu + m) G_R$:
- **Mass-flip component $S_{01} = m G_R$ vs. $\frac{1}{2} m J_0(m\tau)$:** $r = +0.9899$.
- **Chiral-R component $D_+ G_R$ vs. $-\frac{1}{2} m \frac{t-x}{\tau} J_1(m\tau)$:** $r = +0.7280$, zero-parameter slope $= +1.020$ (ideal $+1.000$).
- **Chiral-L component $D_- G_R$ vs. $-\frac{1}{2} m \frac{t+x}{\tau} J_1(m\tau)$:** $r = +0.7806$, zero-parameter slope $= +1.142$ (ideal $+1.000$).
- **Fermionic CAR vacuum:** the Hermitian CAR kernel $K_{\text{CAR}} = i(S_R - \gamma^0 S_R^\dagger \gamma^0)\gamma^0$ (Hermiticity error `0.00e+00`) defines a Pauli-exclusive Dirac-sea projector $P_+$ ($\|P_+^2 - P_+\|_\infty = 1.83\times 10^{-15}$, rank `449/900`), with exact pure-state Peschel entropy $S_{\text{ferm}}(\text{full}) = 0.000000$ and exact complement symmetry $S_{\text{ferm}}(x > 0) = S_{\text{ferm}}(x \le 0) = 103.3506$.

---

## 4. Scale-Stable Intrinsic 3+1D Spectral Peak & Non-Perturbative Hasse Monte Carlo

![Scale-Stable 3+1D Spectral Peak and Localized Backreaction](figures/hasse_dim_and_backreaction.svg)

Evaluating the dimension-agnostic bare Hasse resolvent $G_R = L(I + \gamma L)^{-1}$ ($\gamma = 0.08$) across Minkowski dimensions $d = 1+1 \dots 5+1$, KR-3, and ER-DAG reveals two sharp structural laws:

| Family | $\lambda_{\max}(W_{\text{SJ}})$ ($N=120 / 240 / 420$) | $\operatorname{PR}(W_{\text{SJ}})$ ($N=120 / 240 / 420$) | $\text{Bal}$ ($N=420$) |
|---|---:|---:|---:|
| `1+1D Mink` | `6.55 / 7.61 / 9.12` | `0.291 / 0.291 / 0.288` | `5.00` |
| `2+1D Mink` | `10.48 / 14.49 / 18.37` | `0.255 / 0.257 / 0.260` | `1.17` |
| **`3+1D Mink`** | **`11.07 / 18.76 / 25.48`** *(peak)* | **`0.210 / 0.204 / 0.208`** | `0.72` |
| `4+1D Mink` | `8.94 / 14.23 / 22.46` | `0.144 / 0.148 / 0.150` | `0.49` |
| `5+1D Mink` | `6.62 / 12.27 / 19.40` | `0.104 / 0.106 / 0.108` | `0.22` |
| `KR-3` | `48.06 / 159.58 / 456.01` | `0.151 / 0.073 / 0.034` *($\to 0$)* | **`0.00`** |
| `ER(0.15)` | `8.97 / 12.57 / 17.27` | `0.349 / 0.348 / 0.343` | **`0.00`** |

- **Scale-stable 3+1D spectral peak:** unlike combinatorial $A_{\text{RCD4D}}$ (which drifted to 4+1D at $N = 420$), the SJ vacuum spectral norm $\lambda_{\max}(W_{\text{SJ}})$ (and $\lambda_{\max}\cdot\operatorname{PR}$ at $N \ge 240$) peaks strictly at **3+1D** across all tested scales up to $N = 420$.
- **Asymptotic KR-3 separation:** $\operatorname{PR}(W_{\text{SJ}})$ is $N$-invariant on every Minkowski manifold while collapsing as $O(1/N)$ on KR-3, and $\text{Bal}$ vanishes identically on both KR-3 and ER-DAG.
- **Connected Non-Perturbative Hasse Monte Carlo ($N = 80$, 500 proposals):** under the unified action $\text{Bal}\cdot\operatorname{PR}(W_{\text{SJ}})$ ($\beta = 15$), a KR-3 poset **escapes the 3-layer trap** (`h: 3 -> 12`, $\langle k\rangle: 10.07 \to 3.56$, $S: 0.0000 \to 4.3629$, `acc = 428/500`), solving the global KR-3 domination pathology of purely combinatorial actions.

---

## 5. Honest Open Walls

1. **Unconstrained 3+1D Monte Carlo attractor:** while $\text{Bal}\cdot\operatorname{PR}(W_{\text{SJ}})$ drives KR-3 out of the 3-layer trap, connected 3+1D Minkowski at $N = 80$ still drifts downward in Myrheim–Meyer dimension (`d_MM: 2.61 -> 1.75`, `acc = 302/500`) because $\text{Bal}\cdot\operatorname{PR}$ remains larger in 1+1D than 3+1D. Constructing a single MC action that simultaneously beats KR-3/ER-DAG globally *and* stabilizes a 3+1D attractor at $N \ge 200$ remains open.
2. **3+1D Dirac spinors & non-Abelian gauge fields:** our Dirac propagator and CAR vacuum are verified in 1+1D; extending the null-Hasse spinor construction to 3+1D 4-component Dirac spinors and $SU(2)/SU(3)$ link holonomies is the natural next step.
3. **Dynamical self-consistent metric-matter iteration:** we verified localized vacuum backreaction on a fixed weak-field Newtonian background; closing the loop to iteratively update causal relations from $\langle T_{\mu\nu}\rangle_{\text{SJ}}$ remains open.

---

## 6. Reproducibility

```bash
# Fast smoke test (~5s)
python3 scripts/hasse_qg_matter/hasse_qg_benchmark.py --quick

# Full paper benchmark
python3 scripts/hasse_qg_matter/hasse_qg_benchmark.py
```

## References

- Johnston, S. (2009). Feynman propagator for a free scalar field on a causal set. *Physical Review Letters*, 103(18), 180401.
- Johnston, S. (2010). *Quantum Fields on Causal Sets*. PhD thesis, Imperial College London.
- Sorkin, R. D. (2014). Expressing entropy globally in terms of (4D) field-correlations. *Journal of Physics: Conference Series*, 484, 012004.
- Sorkin, R. D., & Yazdi, Y. K. (2018). Entanglement entropy in causal set theory. *Classical and Quantum Gravity*, 35(7), 074004.
- Jacobson, T. (1995). Thermodynamics of spacetime: The Einstein equation of state. *Physical Review Letters*, 75(7), 1260.
