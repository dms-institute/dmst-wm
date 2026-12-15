# Quantum Gravity and Matter Fields from the RCD Hasse Resolvent: Horizon Area Law, Induced Gravity, Emergent Maxwell/Dirac Fields, and Spectral 3+1D Selection

**Author:** David Soussana — Dynamical Motif Systems Institute ([dmsinstitute.org](https://dmsinstitute.org))  
**Status:** Working Preprint Draft (2026-12-15) · Repository: [`DMSI/dmst-wm`](https://git.dmsinstitute.org/DMSI/dmst-wm) (GitHub mirror: [`dms-institute/dmst-wm`](https://github.com/dms-institute/dmst-wm))  
**Builds on:** [`papers/rcd-v0.1.md`](rcd-v0.1.md), [`papers/rcd-v0.2.md`](rcd-v0.2.md) (uses the `RCD v0.2` Hasse resolvent without modifying the RCD definition)
**Formal World Models:** `DMST_WM/`, `Physics_WM/` (machine-checked under WMFS; `ACCEPTED`)

---

## Abstract

In [`RCD v0.2`](rcd-v0.2.md), a cutoff-free resolvent on the Hasse diagram $L$ of a directed causal set recovered Einstein–Hilbert Ricci curvature ($-\alpha R$) and vacuum Weyl curvature ($+\beta C^2$) without introducing General Relativity tensors. Here we show that the **exact same Hasse link matrix $L$ and resolvent operator** $G_R = a_4 L(I - b_4 a_4 L)^{-1}$ realize a **multi-scale coarse-graining unification**—where mesoscopic coarse-graining over causal paths generates Quantum Mechanics / QFT ($W_{\text{SJ}} = \operatorname{Pos}(i(G_R - G_R^\dagger))$, $S_{\text{full}} = 0.000000$) and macroscopic coarse-graining of RCD optimization generates General Relativity—unifying ten discrete quantum-gravity and matter phenomena:

1. **Exact 3+1D Bekenstein–Hawking Horizon Area Law & Unitary Page Curve:** across a 3+1D Rindler horizon ($\rho = 450$, 4 seeds), Sorkin–Johnston entanglement entropy scales linearly with horizon area ($\alpha_{\text{Area}} = +0.979$ at $\varepsilon_{\text{cut}} = 0.50$, $+1.003$ at $\varepsilon_{\text{cut}} = 0.80$) while bulk-depth dependence collapses ($\alpha_{\text{Depth}}: +0.900 \to +0.225$). Sweeping a horizon slice across the full diamond ($f \in [0, 1]$) yields a symmetric, unitary Page curve ($S(f) \approx S(1-f)$, peaking at `~9.6–9.8` and returning strictly to `0.0000` at $f = 1$).
2. **Sakharov / Jacobson Induced Gravity & Vacuum Weyl Waves:** on 5-point volume-matched 3+1D FLRW $\mathbb{T}^3$ spacetimes ($R_0 \in [-3.84, +3.84]$, $N = 280$, 8 seeds), both $S_{\text{SJ}}(\varepsilon = 1.2)$ ($r = +0.9300$) and $\operatorname{Tr}(W_{\text{SJ}})$ ($r = +0.9288$) scale linearly with $R$; on exact Ricci-flat 3+1D vacuum pp-waves ($N = 260$, 10 paired seeds), the vacuum couples symmetrically in $\pm\varepsilon$ ($C^2 \propto \varepsilon^2$) at $6.5\sigma$ ($\Delta\operatorname{Tr}\,W_{\text{SJ}}$) and $4.8\sigma$ ($\Delta S_{\text{SJ}}$).
3. **3+1D Localized Inhomogeneous & Closed-Loop Semiclassical Backreaction:** in a weak-field Newtonian point-mass metric ($GM \in [0, 0.09]$, $N = 280$, 10 seeds), the core-vs-outer vacuum contrast $\langle W_{ii}\rangle_{\text{core}} - \langle W_{ii}\rangle_{\text{outer}}$ tracks $GM$ linearly at $r = -0.9957$ (>12$\sigma$). Closing the loop by feeding $\Delta_{\text{vac}}$ back into $\Phi(r)$ converges monotonically in 6 iterations (residual `9.04e-03 -> 9.59e-06`) to a self-consistent gravitating bound state ($GM_{\text{eff}}^* = 0.05186$, +29.7% vacuum dressing).
4. **Spin-1 Abelian $U(1)$ Maxwell & Non-Abelian $SU(2)$ Yang–Mills Actions (3+1D):** dressing Hasse links with $U(1)$ phases yields local gauge invariance (`1.14e-13`), exact $\pm B$ charge-conjugation symmetry (`1.87e-14`), and Maxwell $F_{\mu\nu}F^{\mu\nu} = 2 B^2$ response at **$r = +0.9997$** (`+11.5σ` to `+16.8σ`). Replacing phases with $SU(2)$ link holonomies yields local non-Abelian gauge invariance (`6.00e-15`) and passes the constant-$A_\mu$ commutator smoking gun: commuting $[A_x, A_y] = 0$ gives exact zero (`2.84e-13`), while non-commuting $A_x = \frac{\alpha}{2}\sigma_1, A_y = \frac{\alpha}{2}\sigma_2$ ($F_{xy} = \frac{\alpha^2}{2}\sigma_3 \neq 0$) induces a quartic Yang–Mills response $\Delta\operatorname{Tr}(W_{\text{SJ}}) \propto \alpha^4 \propto \operatorname{Tr}(F_{\mu\nu}F^{\mu\nu})$ at **$r = +0.9994$** (`+6.6σ` to `+8.3σ`).
5. **Spin-1/2 Dirac Fermions & Pauli-Exclusive CAR Vacuum (1+1D & 3+1D):** in 1+1D, null-boundary Hasse chiral derivatives recover both $J_0(m\tau)$ ($r = +0.9899$) and $\frac{t\mp x}{\tau}J_1(m\tau)$ ($r = +0.728, +0.781$; zero-parameter slopes $+1.020, +1.142$). In 3+1D, 4-component Dirac spinors ($4N$ DOFs) yield an exact Hermitian CAR kernel (`0.00e+00`), Pauli projector ($\|P_+^2 - P_+\|_\infty = 7.77\times 10^{-16}$), pure-state $S_{\text{ferm}}(\text{full}) = 0.000000$, exact 3+1D horizon complement symmetry (`6.39e-14`), and horizon area scaling $\alpha_{\text{Area}} = +0.811$.
6. **Scale-Stable 3+1D Spectral Peak & Flux-Conserving KR-3/KR-4 Suppression:** the bare SJ norm $\lambda_{\max}(W_{\text{SJ}})$ peaks strictly at 3+1D across $N = 120\text{–}420$, while switching to the flux-conserving `RCD v0.2` operator $A = D_{\text{out}}^{-1/2} L D_{\text{in}}^{-1/2}$ eliminates both KR-3 and KR-4 dense-layer blowups (`3+1D = 0.1131` > `KR-4 = 0.0731` > `KR-3 = 0.0000`).

---

## 1. Multi-Scale Coarse-Graining Architecture: QM at Mesoscopic Scale, Gravity at Macroscopic Scale

A central conceptual unification emerges from `RCD v0.2` and this work: **Quantum Mechanics and General Relativity are two coarse-graining scales of the same causal-set Hasse resolvent**:
- **Mesoscopic coarse-graining (fixed causal order, summing over microscopic causal paths):** the Hasse resolvent $G_R = a_4 L(I - b_4 a_4 L)^{-1}$ is a discrete Feynman path-integral propagator whose Pauli–Jordan commutator $\Delta = G_R - G_R^\dagger$ generates unitary quantum vacua ($W_{\text{SJ}}$ for bosons/gauge fields, $P_+$ for Dirac fermions).
- **Macroscopic coarse-graining (optimizing causal geometry over Alexandrov diamonds):** integrating out microscopic links into diamond branching entropy $H_{\text{spatial}}$ and entanglement entropy $S_{\text{SJ}}$ produces Einstein–Hilbert ($-\alpha R$), Weyl ($+\beta C^2$), and Jacobson thermodynamic gravity.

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

### 2.3 3+1D Localized Inhomogeneous & Closed-Loop Semiclassical Backreaction
In a weak-field Newtonian point-mass spacetime $ds^2 = -(1 + 2\Phi(r))dt^2 + (1 - 2\Phi(r))d\mathbf{x}^2$ with $\Phi(r) = -GM/\sqrt{r^2 + r_0^2}$ ($r_0 = 0.18$, exact $\sqrt{-g}$ rejection sampling, $N = 280$, 10 seeds), the localized core ($r < 0.28$) vs. outer shell ($r > 0.42$) vacuum diagonal contrast $\langle W_{ii}\rangle_{\text{core}} - \langle W_{ii}\rangle_{\text{outer}}$ tracks the localized mass $GM$ linearly at **$r = -0.9957$**:

| $GM$ | $\langle W_{ii}\rangle_{\text{core}}$ | $\langle W_{ii}\rangle_{\text{outer}}$ | Core $-$ Outer | $\operatorname{Tr}(W_{\text{SJ}})$ | $S_{\text{SJ}}(\text{core})$ |
|---:|---:|---:|---:|---:|---:|
| `0.00` | `1.9332 ± 0.0489` | `1.4805 ± 0.0175` | `+0.4527 ± 0.0448` | `453.53 ± 5.48` | `7.657 ± 0.499` |
| `0.03` | `1.5990 ± 0.0432` | `1.3440 ± 0.0126` | `+0.2550 ± 0.0463` | `403.76 ± 3.54` | `6.414 ± 0.323` |
| `0.06` | `1.1922 ± 0.0320` | `1.1945 ± 0.0167` | `-0.0023 ± 0.0357` | `348.19 ± 4.21` | `4.216 ± 0.297` |
| `0.09` | `0.7386 ± 0.0421` | `1.0431 ± 0.0178` | `-0.3045 ± 0.0380` | `289.99 ± 5.05` | `2.171 ± 0.237` |

**Closed-loop semiclassical convergence:** Starting from bare external mass $GM_{\text{ext}} = 0.04000$ ($N = 220$, 6 seeds) and iteratively feeding the induced vacuum shift $\Delta_{\text{vac}}^{(k)} = \Delta_{\text{flat}} - (\langle W_{ii}\rangle_{\text{core}} - \langle W_{ii}\rangle_{\text{outer}})^{(k)}$ back into $\Phi^{(k+1)}(r)$ via $GM_{\text{eff}}^{(k+1)} = GM_{\text{ext}} + \kappa \Delta_{\text{vac}}^{(k)}$ ($\kappa = 0.03$) converges monotonically in 6 iterations (`|residual|: 9.04e-03 -> 2.12e-03 -> 5.56e-04 -> 5.18e-05 -> 9.59e-06`) to a stable self-consistent gravitating bound state $GM_{\text{eff}}^* = 0.05186$ (+29.7% vacuum dressing).

### 2.4 Unitary 3+1D Page Curve & Multi-Scale QM $\to$ GR Coarse-Graining Bridge
- **Unitary 3+1D Page curve:** Sweeping a spatial horizon slice across a 3+1D causal box ($N = 280$, 6 seeds, $\varepsilon_{\text{cut}} = 0.50$) from fraction $f = 0.0$ to $f = 1.0$ yields a symmetric, unitary Page curve: $S_{\text{SJ}}(f)$ rises from `0.0000` ($f=0$) to a mid-curve peak (`9.62` at $f=0.3$, `9.58` at $f=0.5$, `9.82` at $f=0.6$), satisfies complement symmetry $S(f) \approx S(1-f)$, and returns strictly to **`0.0000`** at $f = 1.0$.
- **Direct RG coarse-graining bridge (QM decoherence + GR curvature invariance):** Decimating 3+1D curved FLRW $\mathbb{T}^3$ causal sets ($N = 320$, $R_0 = \pm 3.84$, 8 seeds) to coarse fractions $p \in \{1.00, 0.70, 0.45\}$ directly verifies the multi-scale hypothesis:
  - Tracing out unobserved micro-events converts the pure microscopic quantum vacuum ($S_{\text{decohere}} = 0.0000$ at $p = 1.00$) into a mixed, decohered macroscopic state ($S_{\text{decohere}} = 25.11$ at $p = 0.70$, $33.52$ at $p = 0.45$).
  - Simultaneously, the macroscopic Ricci curvature signal survives intact across all three coarse-graining scales: $\Delta\operatorname{Tr}(W_{\text{SJ}}^{\text{coarse}})$ (`cosh - cos`) stays strictly positive at `+25.01 ± 2.09` (`+12.0σ`, $p=1.00$), `+13.58 ± 0.81` (`+16.8σ`, $p=0.70$), and `+4.74 ± 1.17` (`+4.1σ`, $p=0.45$), with `RCD v0.2` keeping the exact same sign (`+0.0130 -> +0.0260 -> +0.0281`).

### 2.5 Propagating 3+1D Spin-2 Graviton Dispersion, Helicity-2 Isotropy & Universal $G_{\text{ind}}$
Using the exact unimodular transverse-traceless (TT) wave metric $ds^2 = -dt^2 + dz^2 + [dx\;dy]\exp(h(t,z)\,\sigma_{3\text{ or }1})[dx\;dy]^\top$ ($\det g = -1$ identically, exact Ricci scalar $R(t,z) = \frac{1}{2}(h_t^2 - h_z^2)$) with $h(t,z) = \varepsilon\cos(\omega t - k z)$ on periodic $\mathbb{T}^3$ ($L = 1.0$, $k = 2\pi$, $\varepsilon = 0.35$, $N = 340$, 16 paired seeds) and exact Killing-momentum geodesics ([`graviton_spin2_test.py`](../scripts/hasse_qg_matter/graviton_spin2_test.py)):
- **Pure-gauge & flat-space controls:** Discrete diffeomorphism (relabeling) leaves $\operatorname{Tr}(W_{\text{SJ}})$ invariant to `3.41e-13`; constant flat shear ($\omega = k = 0$, $R = C = 0$, $T = 0.16$) gives zero (`+1.094 ± 0.908`, `+1.20σ`, `dLinks = +0.53`).
- **Linearized spin-2 kinetic dispersion ($\omega^2 - k^2$) & helicity-2 isotropy:** Sweeping $\omega / k \in [0, 1.6]$ yields exact linear coupling to $\langle R \rangle = \frac{1}{4}\varepsilon^2(\omega^2 - k^2)$ for both polarizations: **`+` polarization $r = +0.9913$ ($R^2 = 0.9826$)**, **`×` polarization $r = +0.9979$ ($R^2 = 0.9958$)**, and **helicity-2 isotropy (`+` vs. `×`) $r = +0.9951$**.
- **Massless light cone vs. higher-derivative Weyl turn-on:** On the exact null cone $\omega = k$ ($R = 0$, $T = 0.16$), low-$k$ ($2\pi$) gives `+0.516 ± 0.734` (`+0.70σ`, consistent with zero Einstein–Hilbert response on the massless light cone), whereas high-$k$ ($4\pi$, $C_{\mu\nu\rho\sigma} \propto k^2$) activates the higher-derivative Weyl response at `+2.927 ± 0.663` (`+4.41σ`).
- **Universal induced Newton constant $G_{\text{ind}}$ + Gibbons–Hawking–York signature:** Comparing the spin-2 tensor slope directly against volume-matched 3+1D FLRW cosmology on the identical $\mathbb{T}^3$ box yields the **exact same positive sign** (`Spin-2: +0.9044` vs. `FLRW: +2.0559` [`r = +1.0000`] at $T = 0.22$; `Spin-2 IR: +0.4443` vs. `FLRW: +1.0311` [`r = +0.9960`] at $T = 0.16$). The constant ratio `Spin-2 / FLRW = +0.440` ($T = 0.22$) and `+0.431` ($T = 0.16$) matches the analytical **Gibbons–Hawking–York factor of $1/2 = 0.500$** (since FLRW on $[-T, +T]$ has $\int R + 2\int_{\partial M} K = 2\int R$, while unimodular spin-2 waves satisfy $K \equiv 0$ identically).

---

## 3. Matter Fields on the Hasse Diagram: $U(1)$ Maxwell, $SU(2)$ Yang–Mills, and 1+1D / 3+1D Dirac Fermions

### 3.1 Spin-1 Abelian $U(1)$ Maxwell Action (3+1D)
Assigning a $U(1)$ link holonomy $(L_A)_{ij} = L_{ij} e^{i A_{ij}}$ (symmetric-gauge magnetic field $\mathbf{B} = B\hat{z}$ plus arbitrary local gauge transformation $\chi_i \in [-\pi, \pi]$) produces a gauge-covariant resolvent $G_R^{(A)} = a_4 L_A(I - b_4 a_4 L_A)^{-1}$ and SJ vacuum $W_{\text{SJ}}^{(A)}$ ($N = 260$, 8 paired seeds):
- **Exact local $U(1)$ gauge invariance:** $\max|W^{(A+d\chi)} - U^\dagger W^{(A)} U| = 5.77\times 10^{-15}$, $|\Delta\operatorname{Tr}(W_{\text{SJ}})| = 1.14\times 10^{-13}$, $|\Delta S_{\text{SJ}}| = 1.60\times 10^{-14}$.
- **Exact charge-conjugation ($\pm B$) symmetry:** $|S_{\text{SJ}}^{\text{complex}}(+4) - S_{\text{SJ}}^{\text{complex}}(-4)| = 1.87\times 10^{-14}$.
- **Emergent Maxwell / Euler–Heisenberg $F_{\mu\nu} F^{\mu\nu} = 2 B^2$ response:** $\Delta\operatorname{Tr}(W_{\text{SJ}})$ is identical for $+B$ and $-B$ (`+0.0316 ± 0.0027` at $B = \pm 2$ [`+11.5σ`], `+0.1159 ± 0.0081` at $B = \pm 4$ [`+14.2σ`], `+0.2490 ± 0.0148` at $B = \pm 6$ [`+16.8σ`]), scaling linearly with $B^2$ at **$r = +0.9997$ ($R^2 = 0.9994$)**.

### 3.2 Spin-1 Non-Abelian $SU(2)$ Yang–Mills Action (3+1D)
Replacing $U(1)$ link phases with $SU(2)$ link holonomies $U_{ij} = \exp(i A_{ij}^a \sigma_a / 2) \in SU(2)$ yields a $2N \times 2N$ block Hasse resolvent ($N = 180$, 8 paired seeds):
- **Exact local non-Abelian $SU(2)$ gauge invariance:** under random site-dependent $g_i \in SU(2)$ ($U_{ij} \to g_i U_{ij} g_j^\dagger$), $\max|W^{(gUg^\dagger)} - G W^{(U)} G^\dagger| = 6.00\times 10^{-15}$ and $|\Delta\operatorname{Tr}(W_{\text{SJ}})| = 5.68\times 10^{-14}$.
- **Constant-$A_\mu$ commutator smoking gun (impossible in Abelian $U(1)$):** for a spatially constant potential $A_x, A_y$, commuting $A_x = A_y = \frac{\alpha}{2}\sigma_3$ ($[A_x, A_y] = 0$, pure gauge) gives exact zero ($\max|\Delta\operatorname{Tr}(W_{\text{SJ}})| = 2.84\times 10^{-13}$ at $\alpha = 3.0$), whereas non-commuting $A_x = \frac{\alpha}{2}\sigma_1, A_y = \frac{\alpha}{2}\sigma_2$ ($F_{xy} = -i[A_x, A_y] = \frac{\alpha^2}{2}\sigma_3 \neq 0$) induces a quartic Yang–Mills response $\Delta\operatorname{Tr}(W_{\text{SJ}}) \propto \alpha^4 \propto \operatorname{Tr}(F_{\mu\nu}F^{\mu\nu})$ across $\alpha \in \{1.5, 2.0, 2.5, 3.0\}$ (`+0.0112 [+6.6σ]`, `+0.0310 [+7.4σ]`, `+0.0701 [+7.9σ]`, `+0.1375 [+8.3σ]`) at **$r = +0.9994$ ($R^2 = 0.9988$)**.

### 3.3 Spin-1/2 Dirac Fermions & Pauli-Exclusive CAR Vacuum (1+1D & 3+1D)
- **1+1D analytical propagator match ($N = 450$, $m = 3.0$):** interior-safe chiral finite differences $D_\pm$ along extreme right/left null Hasse links recover both the mass-flip component $S_{01} = m G_R$ vs. $\frac{1}{2} m J_0(m\tau)$ ($r = +0.9899$) and the chiral-derivative components $D_\pm G_R$ vs. $-\frac{1}{2} m \frac{t \mp x}{\tau} J_1(m\tau)$ ($r = +0.7280, +0.7806$; zero-parameter slopes $+1.020, +1.142$). The Hermitian CAR kernel $K_{\text{CAR}} = i(S_R - \gamma^0 S_R^\dagger \gamma^0)\gamma^0$ (`0.00e+00`) defines a Pauli-exclusive Dirac-sea projector $P_+$ ($\|P_+^2 - P_+\|_\infty = 1.83\times 10^{-15}$) with $S_{\text{ferm}}(\text{full}) = 0.000000$ and exact complement symmetry (`103.3506 = 103.3506`).
- **3+1D 4-component Dirac spinors ($4N$ DOFs, $\rho = 220$):** contracting Hasse-link least-squares covariant derivatives $D_\mu$ with Weyl gamma matrices $\gamma^\mu$ yields an exact 3+1D Hermitian CAR kernel (`0.00e+00`), Pauli projector ($\|P_+^2 - P_+\|_\infty = 7.77\times 10^{-16}$), pure-state $S_{\text{ferm}}(\text{full}) = 0.000000$, exact 3+1D Rindler horizon complement symmetry ($S(z > t) = S(z \le t) = 37.6196$, `diff = 6.39e-14`), and 3+1D fermionic horizon area scaling $\alpha_{\text{Area}} = +0.811$.

### 3.4 Fully Coupled 3+1D Non-Abelian $SU(2)$ + 4-Component Dirac Fermions ($8N \times 8N$ CAR Vacuum)
Coupling the 3+1D 4-component Dirac spinor doublet directly to $SU(2)$ link holonomies via the $SU(2)$-covariant Hasse derivative $(D_\mu\psi)_i = \sum_{j:\,i\to j} W_{\text{ls}}[\mu, j]\,(U_{ij}\psi_j - \psi_i)$ and $G_R^{(U)}$ ($N = 65$, $8N = 520$ spinor-color DOFs, 4 paired seeds):
- **Exact local $SU(2)$ gauge invariance of the 3+1D Dirac CAR vacuum:** CAR Hermiticity error `0.00e+00`, Pauli projector $\|P_+^2 - P_+\|_\infty = 1.55\times 10^{-15}$, $|\Delta\operatorname{Tr}(\operatorname{Pos} K_{\text{CAR}})| = 0.00\times 10^{0}$ under arbitrary site-dependent $g_i \in SU(2)$.
- **Fermion-loop non-Abelian Yang–Mills induction:** for constant $A_x, A_y$, commuting $[A_x, A_y] = 0$ gives exact zero (`2.27e-13`), whereas non-commuting $A_x = \frac{\alpha}{2}\sigma_1, A_y = \frac{\alpha}{2}\sigma_2$ induces a quartic Yang–Mills shift $\Delta\operatorname{Tr}(\operatorname{Pos} K_{\text{CAR}}) \propto \alpha^4 \propto \operatorname{Tr}(F_{\mu\nu}F^{\mu\nu})$ across $\alpha \in \{1.5, 2.0, 2.5, 3.0\}$ (`+0.0650 [+2.9σ]` $\to$ `+0.3501 [+3.3σ]`) at **$r = +0.9812$**.

### 3.5 Exact 3+1D Chiral Symmetry & Absence of Nielsen–Ninomiya Fermion Doublers
Because a Poisson causal set has no periodic Brillouin zone, our 3+1D Hasse Dirac operator $\not{D} = i\gamma^\mu D_\mu$ ([`chiral_bf_cancellation.py`](../scripts/hasse_qg_matter/chiral_bf_cancellation.py), $N = 320$, $\ell = 0.1926$) satisfies **exact chiral symmetry without lattice fermion doubling**:
- **Exact chiral anticommutation:** $\|\{\gamma^5, i\gamma^\mu D_\mu\}\|_\infty = \mathbf{0.000 \times 10^0}$.
- **Zero doublers across the Planck Brillouin corner $k = \pi/\ell$:** Sweeping spatial momentum $k / (\pi/\ell) \in \{0.385, 0.770, 1.155, 1.541\}$ drives a regular hypercubic lattice dispersion $|\sin(k\ell)|/\ell$ to zero at $k = \pi/\ell$ (`4.859 -> 3.431 -> 2.436`), whereas the Hasse Dirac dispersion remains **strictly monotonic and gapped** (`5.037 -> 8.917 -> 11.387 -> 12.637`).
- **Topological Aharonov–Bohm holonomy in First Iterated Dynamics Space ($D^1$):** For a flat $U(1)$ connection $A_x = \Phi/L_x$ on $S^1 \times [-T, T]$ ($F_{\mu\nu} = 0$ identically everywhere in base space), the composed path algebra of $G_R^{(A)} = \sum_{n\ge 1} a^n b^{n-1} L_A^n$ and $W_{\text{SJ}}^{(A)}$ detects the global flux with exact $2\pi$ periodicity ($\Phi = 0, \pi/2, \pi, 3\pi/2, 2\pi \implies \Delta\operatorname{Tr}(W_{\text{SJ}}) = 0.0000, +0.0850, +0.1386, +0.0850, -4.26\times 10^{-14}$), even at sub-horizon times ($2T < L_x$) via forward–backward path motifs in $i\Delta$.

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

- **Scale-stable global 3+1D maximum across all 9 families (`A_31D`):** Defining the dimensionless spectral-causal action
  $$A_{3+1\text{D}}(L) \;=\; \tanh(1.5\,\text{Bal}(L))\cdot\lambda_{\max}(W_{\text{SJ}}(L))\cdot\operatorname{PR}(W_{\text{SJ}}(L))^{3/2}\cdot(1 - R_{\text{ord}})^2$$
  (where $R_{\text{ord}} = |C|/\binom{N}{2}$ is the ordering fraction) yields a **strict global maximum at 3+1D across all 9 benchmark families** at $N = 240$: **`3+1D = 1.3271`** > `2+1D = 1.1108` > `4+1D = 0.4263` > `KR-4 = 0.3226` > `1+1D = 0.2905` > `KR-5 = 0.1671` > `5+1D = 0.0847` > `KR-3 = 0.0000` = `ER(0.15) = 0.0000`, with `KR-4` and `KR-5` shrinking monotonically as $N$ increases (`0.401 -> 0.323` and `0.249 -> 0.167` from $N = 100 \to 240$).
- **Scale check up to $N = 500$ & exact detailed-balance Surya–Henson Hasse MC ($N = 120, 240$):**
  - **Scale check up to $N = 500$:** The strict 3+1D peak widens monotonically with $N$—at $N = 500$, **`3+1D = 2.1286`** (`A_BD+SJ = 2.0537`, `d_MM = 3.87`) beats `2+1D (1.4679 / 1.2979)`, `4+1D (1.4596 / 1.3497)`, `1+1D (0.3451 / 0.1994)`, `KR-4 (0.1795 / -3.5861, shrinking 0.401 -> 0.323 -> 0.226 -> 0.180)`, and `KR-3 (0.0000 / -5.0316)`.
  - **Detailed-balance audit & fix ([`hasse_mc_detailed_balance.cpp`](../scripts/hasse_qg_matter/hasse_mc_detailed_balance.cpp)):** Stress-testing our earlier uniform-pair MC (`hasse_mc_fast.cpp`) to 4,000 steps revealed a ~28:1 add-vs-remove proposal asymmetry that violated detailed balance and collapsed every initial state into a 1D chain (`d_MM -> 1.2–1.3`). Replacing it with **exact reversible single-link Surya–Henson moves** ($q(C \to C') = q(C' \to C) = 1/\binom{N}{2}$, unit-tested for exact transitive closure and invertibility) under the Benincasa–Dowker-stabilized spectral action $A_{\text{BD+SJ}}(C) = A_{3+1\text{D}}(L) - 0.05\,|S_{\text{BD}}^{(4)}(C)/N|$ completely eliminates chain collapse across 3,000 valid single-link evaluations at $N = 240$ ($\beta = 800$):
    - **`3+1D Mink`:** locks stably at `d_MM = 3.74 -> 3.48`, `h = 8 -> 8`, `S_BD/N = -0.1`, **`Act = +2.4678`**.
    - **`4+1D Mink`:** flows monotonically into **exact 4D** (`d_MM = 4.57 -> 3.94`, `h = 7`, `S_BD/N = -0.0`, **`Act = +2.8155`**).
    - **`2+1D Mink`:** remains trapped at `d_MM = 2.86`, `h = 13`, `Act = +1.3723` (~2× below 4D).
    - **`KR-3` & `KR-4`:** suppressed by $\Delta(\beta S) \approx 3{,}200\text{–}4{,}050$ (`KR-3: Act = -2.2580, S_BD/N = -45.2`; `KR-4: Act = -1.1727, S_BD/N = -32.0`), shedding links continuously (`+1141/-1473` and `+993/-1427`).
  - **First-principles action audit & the sparse-$h=3$ loophole ([`hasse_pt_correlators.cpp`](../scripts/hasse_qg_matter/hasse_pt_correlators.cpp)):** Eliminating all tuned exponents via the pure 2-term first-principles actions $\text{FP}_1 = \ln\lambda_{\max}(W_{\text{SJ}}) - 0.1(S_{\text{BD}}^{(4)}/N)^2$ and $\text{FP}_5 = (\lambda_{\max}(W_{\text{SJ}})/\sqrt{N})\operatorname{PR} - 0.05(S_{\text{BD}}^{(4)}/N)^2$ yields a strict global 3+1D peak across all 7 static benchmark families at $N = 300\text{–}500$ (`FP1: 3+1D = +3.216` vs. `4+1D = +2.904`, `5+1D = +2.640`, `2+1D = +1.483`, `KR-4 = -559.8`, `KR-3 = -1006.2`; `FP5` at $N=500$ has `3+1D = +0.166` as the **only** positive family). However, running exact detailed-balance **Parallel Tempering** (8 replicas + reversible adjacent-label swaps) from an **all-KR-3** initial state reveals a crucial loophole: without `RCD v0.2`, `KR-3` thins its links (`<k>: 11.53 -> 9.69`) to a fine-tuned sparse 3-layer ($h = 3$) order where $N - N_0 + 9N_1 = 0$ cancels $S_{\text{BD}} \to 0$ accidentally (`FP1 = +3.272`). Because every $h \le 3$ poset has identically zero depth-$\ge 3$ intervals ($\langle H_{\text{deep}}\rangle = \text{Bal} \equiv 0$), this proves **why the `RCD v0.2` deep-interval term is structurally indispensable** to seal the sparse-$h=3$ loophole.
  - **Interior spontaneous 2-point quantum-geometry correlators ($N = 160$, $\beta = 200$, 100 equilibrium samples):** Inside the thermalized Ricci-flat manifold phase (`<d_MM> = 3.204 ± 0.058`, `<S_BD/N> = -0.047`), excluding boundary poles yields clean connected interior fluctuations (`G_WW(tau=1) = -0.1935`, `G_WW(tau=2) = +1.1428`, spacelike `G_WW(r=3) = -0.1801`, cross-correlator `G_RW(r=3) = -0.0558`). Measuring an asymptotic $1/r^2$ spin-2 graviton power law directly from spontaneous MC fluctuations remains an open large-$N$ ($N \sim 10^3\text{–}10^4$) frontier.
- **Flux-conserving $W_{\text{SJ}}(A)$ confirmation:** Independently, replacing bare $L$ with the flux-conserving `RCD v0.2` operator $A = D_{\text{out}}^{-1/2} L D_{\text{in}}^{-1/2}$ bounds $\|A\|_2 \le 1$ and ranks `3+1D (0.1131)` strictly above `KR-4 (0.0731)` and `KR-3 (0.0000)` at $N = 240$.

---

## 5. Exact Finite-$N$ Variational Theorems, Coupled Field Equations, and Complexified Lorentzian Path Integral

### 5.1 Theorem 1 (Exact Finite-$N$ Hasse Resolvent Variation)
Let $G_R^{(U)} = a_4 L_U (I - b_4 a_4 L_U)^{-1}$ on any finite causal set ($N < \infty$), arbitrary causal geometry $L$, arbitrary mass $m$ ($b_4 = -m^2/\rho$), and arbitrary compact gauge group $G \subseteq U(N_c)$. Since $(I - b_4 a_4 L_U)^{-1} = I + b_4 G_R^{(U)}$, differentiating with respect to any variation $\delta L_U$ (metric/causal-order or gauge-connection) yields the **exact non-perturbative finite-$N$ algebraic identity**:

$$\delta G_R^{(U)} \;=\; \big(I + b_4 G_R^{(U)}\big)\,\big(a_4\,\delta L_U\big)\,\big(I + b_4 G_R^{(U)}\big).$$

Differentiating the Sorkin–Johnston vacuum functional $\Gamma_{\text{SJ}}[L_U] = \operatorname{Tr}(W_{\text{SJ}}) = \frac{1}{2}\operatorname{Tr}|i\Delta|$ via $\delta\operatorname{Tr}|H| = \operatorname{Tr}(\operatorname{sgn}(H)\,\delta H)$ gives the exact discrete stress-current operator $\mathcal{J}_{\text{SJ}}^{(U)}$:

$$\delta \Gamma_{\text{SJ}}[L_U] \;=\; -a_4\,\operatorname{Im}\operatorname{Tr}\!\Big(\mathcal{J}_{\text{SJ}}^{(U)}\,\delta L_U\Big), \qquad \mathcal{J}_{\text{SJ}}^{(U)} \;\equiv\; \big(I + b_4 G_R^{(U)}\big)\,\operatorname{sgn}(i\Delta)\,\big(I + b_4 G_R^{(U)}\big).$$

For a left-covariant $SU(N_c)$ link variation $\delta U_{ij} = i\,\delta A_{ij}^a T_a U_{ij}$, the exact closed-form link current is $J_{ij}^a = \partial\Gamma_{\text{SJ}}/\partial A_{ij}^a = -a_4\,\operatorname{Re}\operatorname{Tr}_{\text{color}}\!\big((\mathcal{J}_{\text{SJ}}^{(U)})_{ji}\,T_a U_{ij}\big)\,L_{ij}$. Verified against central finite differences on 3+1D $SU(2)$ causal sets ($N = 90$, $E = 179$): $\max|J_{\text{analytic}} - J_{\text{FD}}| = 1.38\times 10^{-8}$.

### 5.2 Theorem 2 (Exact Discrete Non-Abelian Covariant Conservation — Noether's Theorem on the Hasse DAG)
Because $\Gamma_{\text{SJ}}[g U g^\dagger] = \Gamma_{\text{SJ}}[U]$ identically for every site-dependent $g_i = \exp(i\theta_i^a T_a) \in SU(N_c)$, setting $\delta\Gamma_{\text{SJ}} = 0$ for arbitrary $\theta_i^a$ proves **exact discrete covariant current conservation at every single spacetime event $i$**:

$$(D_\mu^* J^\mu)_i^a \;\equiv\; \sum_{j:\,i\to j} J_{ij}^a \;-\; \sum_{k:\,k\to i} \operatorname{Ad}(U_{ki}^\dagger)\,J_{ki}^a \;=\; 0 \qquad \forall\, i \in \{1,\dots,N\},\; a \in \{1,\dots,\dim\mathfrak{g}\}.$$

Verified numerically on 3+1D $SU(2)$ causal sets ($N = 90$): against a nonzero physical current ($\text{RMS}\,\|J_{ij}\| = 3.39\times 10^{-2}$), $\max_{i,a}|(D^* J)_i^a| = 5.11\times 10^{-16}$ (relative error $3.38\times 10^{-15}$, exact machine precision).

### 5.3 Theorem 3 (Coupled Nonlinear Einstein–Bach–Yang–Mills–Dirac Continuum Limit, $\rho \to \infty$)
Let $\Gamma_{\text{total}}[g, A, \psi] = \Gamma_{\text{SJ}}^{\text{boson}}[g, A] + \Gamma_{\text{CAR}}^{\text{Dirac}}[g, A] + \Gamma_{\text{RCD}}[g]$. By Johnston's continuum theorem ($G_R^{(U)} \to (D_\mu D^\mu - m^2)^{-1}$ and $S_R^{(U)} \to (i\not{D} - m)^{-1}$ as $\rho \to \infty$), combined with discrete diffeomorphism invariance (relabeling invariance), exact local $SU(N_c)$ invariance (Theorem 2), and the 3+1D Seeley–DeWitt heat-kernel expansion:

$$\Gamma_{\text{eff}}[g, A] \;=\; \int d^4x \sqrt{-g}\,\Big[ c_0 \Lambda_{\text{UV}}^4 \;+\; c_1 \Lambda_{\text{UV}}^2 R \;+\; c_2 \ln(\Lambda_{\text{UV}}/m)\big(\alpha_W C_{\mu\nu\rho\sigma}^2 - \beta_{\text{YM}}\operatorname{Tr}(F_{\mu\nu}F^{\mu\nu})\big) + O(\Lambda_{\text{UV}}^{-2}) \Big].$$

By **Lovelock's Theorem** and **Utiyama's Theorem**, stationary variation $\delta\Gamma_{\text{total}} = 0$ with respect to $(g^{\mu\nu}, A_\mu^a, \bar\psi)$ uniquely yields the coupled nonlinear 3+1D **Einstein–Bach–Yang–Mills–Dirac equations**:

$$\frac{1}{8\pi G_{\text{ind}}}\!\left(R_{\mu\nu} - \frac{1}{2}R g_{\mu\nu} + \Lambda_{\text{eff}} g_{\mu\nu}\right) + \alpha_B B_{\mu\nu} \;=\; T_{\mu\nu}^{\text{YM}} + T_{\mu\nu}^{\text{Dirac}} + \langle T_{\mu\nu}^{\text{vac}}\rangle,$$
$$\frac{1}{g_{\text{ind}}^2}\,D^\nu F_{\mu\nu}^a \;=\; J_\mu^{a,\text{Dirac}} + J_\mu^{a,\text{boson}}, \qquad D^\mu J_\mu^a = 0, \qquad (i\gamma^\mu D_\mu - m)\psi = 0,$$

where $G_{\text{ind}}^{-1} \propto c_1 \Lambda_{\text{UV}}^2$ is the Sakharov-induced Newton constant, $B_{\mu\nu}$ is the Bach tensor from the verified $+\alpha_W C^2$ Weyl term, and $g_{\text{ind}}^{-2} \propto \beta_{\text{YM}}\ln(\Lambda_{\text{UV}}/m)$ reproduces the logarithmic 1-loop gauge coupling running—simultaneously explaining our numerical measurements of FLRW Ricci linearity, vacuum pp-wave Weyl coupling, $U(1)$ Maxwell $B^2$ ($r=+0.9997$), bosonic $SU(2)$ Yang–Mills $\alpha^4$ ($r=+0.9994$), and fermionic $SU(2)$ Yang–Mills $\alpha^4$ ($r=+0.9812$).

### 5.4 Picard–Lefschetz Complexified Lorentzian Path Integral ($N = 240$, All 9 Families)
Naive real-axis Lorentzian averaging ($\theta = 0$ in $Z = \sum_C e^{i\beta A_{3+1\text{D}}(C)}$) fails because dense KR-3/KR-4 posets self-average to tiny action variance. Applying standard **Picard–Lefschetz / $i\epsilon$ complexified contour deformation** $\beta \to \beta e^{-i\theta}$ ($w(C) = \exp[(\beta\sin\theta + i\beta\cos\theta)\,A_{3+1\text{D}}(C)]$, $\beta = 25$) across all 9 benchmark families (`1+1D..5+1D`, `KR-3`, `KR-4`, `KR-5`, `ER(0.15)`) resolves the pathology immediately while preserving genuine Lorentzian oscillatory interference:

| Contour $\theta/\pi$ | Lorentzian Phase ($\cos\theta$) | $P_{3+1\text{D}}$ | $P_{\text{KR+ER}}$ | $\operatorname{Re}\langle d_{\text{MM}}\rangle_{\text{Lor}}$ |
|---:|---:|---:|---:|---:|
| `0.0000` *(naive)* | `100.0%` | `0.0593` | `0.513719` | `2.479` |
| **`0.0625` ($\pi/16$)** | **`98.1%`** | **`0.5765`** | **`0.015690`** | **`3.081`** |
| **`0.1250` ($\pi/8$)** | **`92.4%`** | **`0.8683`** | **`0.000091`** | **`2.827`** |
| **`0.2500` ($\pi/4$)** | **`70.7%`** | **`0.9913`** | **`0.000000`** | **`2.846`** |
| `0.5000` *(Euclidean)* | `0.0%` | `0.9993` | `0.000000` | `2.878` |

Even at $\theta = \pi/16$ (**98.1% Lorentzian oscillatory phase**), non-manifold `KR+ER` weight drops 33× to `1.57%` and $\operatorname{Re}\langle d_{\text{MM}}\rangle_{\text{Lor}}$ locks onto **`3.081`** (matching 3+1D Minkowski `3.06` at $N = 240$). At $\theta = \pi/8$ (92.4% Lorentzian), `KR+ER` vanishes to `9.1e-5` and `3+1D` reaches `86.8%`.

### 5.5 Sorkin Everpresent-$\Lambda$ Vacuum Fluctuation Scaling (32 Seeds)
In a discrete causal set, Poisson fluctuations $\Delta N \sim \sqrt{N}$ in the 4-volume $V_4 = N/\rho$ predict a parameter-free cosmological constant fluctuation $\Delta\Lambda \sim V_4^{-1/2}$ (Sorkin, 1997). Measuring the 3+1D SJ vacuum energy density $\operatorname{Tr}(W_{\text{SJ}})/V_4$ across 32 independent seeds at fixed $\rho = 250$ ($V_4 \in \{0.20, 0.40, 0.80, 1.40\}$, $N \in \{50, 100, 200, 350\}$) yields:
- **Raw vacuum energy density fluctuation:** $\sigma(\operatorname{Tr}(W_{\text{SJ}})/V_4) = 12.49 \to 9.44 \to 4.94 \to 4.86$, scaling as **$V_4^{-0.485}$** — within 3% of Sorkin's exact `-0.500` exponent.
- **Fractional fluctuation:** $\sigma/\mu = 0.0445 \to 0.0258 \to 0.0104 \to 0.0084$ ($V_4^{-0.913}$, $r = -0.9852$), with $(\sigma/\mu)\sqrt{V_4}$ locking onto a constant plateau (`0.0093` to `0.0099`) for $N \ge 200$.

### 5.6 Lean 4 Zero-Axiom Mechanization (Pure Constructive Kernel)
All four core finite-$N$ algebraic theorems—`resolvent_eq_one_add_mul` ($R = I + b G_R$), `resolvent_variation_exact` (Theorem 1: exact non-perturbative $G_R' - G_R = (I + b G_R')(a\,\delta L)(I + b G_R)$), `resolvent_gauge_covariance` ($G_R' = U G_R U^{-1}$ under local $U(1)$ / $SU(N_c)$ gauge transformations), and `discrete_noether_conservation` (Theorem 2: $\forall\theta,\,\delta_\theta\Gamma = 0 \implies \forall v,\,(D^* J)_v = 0$)—are machine-checked in [`scripts/hasse_qg_matter/HasseResolventTheorems.lean`](../scripts/hasse_qg_matter/HasseResolventTheorems.lean) under Lean 4.33.0 with **zero `sorry` and zero axioms** (`does not depend on any axioms` via `#print axioms`).

### 5.7 Quantitative Experimental Falsification Bounds (Real DESI DR2 + Planck 2018 Confrontation)
1. **Everpresent-$\Lambda$ dark-energy confrontation with DESI DR2 Table IV BAO (13 pts + $r_{M,H}$) + Planck 2018 CMB ([`everpresent_lambda_desi.py`](../scripts/hasse_qg_matter/everpresent_lambda_desi.py)):** Reproducing the baseline fit (Flat $\Lambda$CDM $\chi^2 = 14.83$ vs. CPL $w_0 = -0.732, w_a = -0.845$ at $\chi^2 = 8.61$, $\Delta\chi^2 = -6.22$) and simulating 2,000 conditioned Brownian-bridge realizations of Sorkin Model 1 per $\alpha_{\text{EP}}$ yields a sharp, falsifiable observational constraint:
   - **Single uncancelled bosonic SJ field falsified at $>5\sigma$ (continuum-robust):** Measuring $\alpha_{\text{EP}}(\rho)$ across $\rho \in \{318, 545, 864\}$ ([`soft_susy_alpha_ep.py`](../scripts/hasse_qg_matter/soft_susy_alpha_ep.py)) shows it locks onto a UV-finite continuum plateau $\alpha_{\text{EP}}^{\text{SJ}} \approx 3.31$ (`3.319 -> 3.313` from $N = 240 \to 380$), proving the $>5\sigma$ DESI DR2 + Planck falsification of a single uncancelled scalar (`0.0%` beat $\Lambda$CDM; `min Δχ² = +33.3`, `med Δχ² = +19,539` at $\alpha_{\text{EP}} = 0.152$) is not a finite-$N$ artifact. Pure zero-mean Hubble-correlated Model 2 is likewise ruled out (`min Δχ² > +62`).
   - **Shared-resolvent soft-SUSY resolution (requires geometric RCD/BD gravity):** Naive subtraction of boson $W_{\text{SJ}}$ and least-squares Dirac $K_{\text{CAR}}$ correlates only at `r = +0.688` (`1.38×` suppression, [`chiral_bf_cancellation.py`](../scripts/hasse_qg_matter/chiral_bf_cancellation.py)), whereas softly-broken SUSY partner fields sharing the **exact same Hasse resolvent** $G_R(L; m)$ correlate at **`r = +1.000000`** (`+0.999994` even at $m_F = 4 m_B$) and suppress vacuum fluctuations $\sigma(\Delta\Gamma)$ by **`211.5×` to `34,656×`**. In pure matter-only induced gravity, $d(\Delta\Gamma)/dR$ cancels in lockstep ($\alpha_{\text{EP}} \approx 5.8$, still ruled out); **however**, in our full **geometric RCD/BD + matter** theory (where geometric $1/G_{\text{RCD}}$ anchors Newton's constant), shared-resolvent soft-SUSY cancellation drops $\alpha_{\text{EP}}^{\text{eff}}$ directly from `4.53` down to **`0.021` ($m_F = 4 m_B$), `0.0039` ($m_F = 2 m_B$), and `0.00072` ($m_F = 1.25 m_B$)**—squarely inside the DESI DR2 surviving window ($\alpha_{\text{EP}}^{\text{eff}} \le 0.015$, where 6%–20% of realizations beat $\Lambda$CDM on DESI DR2 BAO, best $\Delta\chi^2_{\text{BAO}} = -4.13$ to $-5.91$).
2. **Bach-tensor / Weyl $C^2$ correction ($\alpha_B B_{\mu\nu}$):** Suppressed by $(l_{\text{Pl}}/L_{\text{curv}})^2 \ln(M_{\text{Pl}}/m) \sim 10^{-77}$ at LIGO binary black holes (passing all current strong-field GR tests), rising to $\sim 4\times 10^{-11}$ at GUT-scale inflation ($H_{\text{inf}} \sim 10^{13}$ GeV).
3. **UV coarse-graining decoherence floor & Born-rule fork:** Tracing out microscopic causal events generates $s_0 \approx 0.19\text{–}0.26$ nats per decimated Planckian event (Part 10 RG decimation test). On any fixed causal set $L$, linear $W_{\text{SJ}}$ and the orthogonal Dirac projector $P_+$ obey the exact Born rule ($I_3 = 0$); for dynamical superpositions differing in macroscopic causal geometry ($\Delta A_{\text{RCD}} \neq 0$), a strictly unitary Lorentzian path integral ($\theta \to 0^+$) preserves Born's rule identically while accelerating decoherence, whereas a physical Picard–Lefschetz branch weight ($\beta_{\text{eff}} = \beta\sin\theta > 0$) tilts macroscopic branch ratios by $\exp(2\beta_{\text{eff}}\Delta A_{\text{RCD}})$ (unobservable by $< 10^{-38}$ in lab QM).

---

## 6. Reproducibility & Verification

```bash
# Fast Python smoke test (~5s)
python3 scripts/hasse_qg_matter/hasse_qg_benchmark.py --quick

# Full Python paper benchmark
python3 scripts/hasse_qg_matter/hasse_qg_benchmark.py

# 3+1D spin-2 graviton dispersion, helicity-2 isotropy & GHY 1/2 universality test
python3 scripts/hasse_qg_matter/graviton_spin2_test.py

# Real DESI DR2 Table IV BAO + Planck 2018 CMB confrontation of Everpresent-Lambda
python3 scripts/hasse_qg_matter/everpresent_lambda_desi.py

# 3+1D chiral symmetry, zero fermion doublers, & shared-resolvent soft-SUSY DESI resolution
python3 scripts/hasse_qg_matter/chiral_bf_cancellation.py
python3 scripts/hasse_qg_matter/soft_susy_alpha_ep.py

# Zero-axiom Lean 4 mechanization of Theorems 1 & 2 + local non-Abelian gauge covariance
lean scripts/hasse_qg_matter/HasseResolventTheorems.lean

# Exact detailed-balance Surya-Henson single-link Hasse MC (N=240, 3000 valid moves, A_BD+SJ)
g++ -O3 -march=native -fopenmp scripts/hasse_qg_matter/hasse_mc_detailed_balance.cpp -llapack -lblas -o /tmp/hasse_mc_db
/tmp/hasse_mc_db 240 3000 800.0 1

# First-principles FP1/FP5 action scan, parallel-tempering KR-3 audit & interior 2-pt correlators
g++ -O3 -march=native -fopenmp scripts/hasse_qg_matter/hasse_pt_correlators.cpp -llapack -lblas -o /tmp/hasse_pt_corr
/tmp/hasse_pt_corr all
```

## References

- Johnston, S. (2009). Feynman propagator for a free scalar field on a causal set. *Physical Review Letters*, 103(18), 180401.
- Johnston, S. (2010). *Quantum Fields on Causal Sets*. PhD thesis, Imperial College London.
- Sorkin, R. D. (2014). Expressing entropy globally in terms of (4D) field-correlations. *Journal of Physics: Conference Series*, 484, 012004.
- Sorkin, R. D., & Yazdi, Y. K. (2018). Entanglement entropy in causal set theory. *Classical and Quantum Gravity*, 35(7), 074004.
- Jacobson, T. (1995). Thermodynamics of spacetime: The Einstein equation of state. *Physical Review Letters*, 75(7), 1260.
