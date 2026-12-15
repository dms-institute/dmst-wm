# Relational Causal Density (RCD v0.1): A Spacetime Definition and Empirical Testbench

**Status:** Working specification (`v0.1`) — Dynamical Motif Systems Institute (`dmst-wm`)  
**Date:** 2026-12-15  
**Code & Reproducibility:** [`scripts/rcd_v0_1/`](../scripts/rcd_v0_1/README.md)

---

## Abstract

Relational Causal Density (RCD) measures how densely distinct, coherent **indirect** causal relations pack into a physical or discrete system per unit of direct structural budget. Earlier working versions of RCD were defined only on pre-drawn discrete graphs via simple-path enumeration, leaving open how to apply RCD to arbitrary physical systems in spacetime, why rigid crystals ("the rock problem") should not cheat by path redundancy, and how to reconcile intensive density with additivity across independent subsystems.

We propose **`RCD v0.1`**, a purely relational spacetime formulation defined for any candidate spacetime tube $\mathcal{S}$:

$$G_{\mathcal{S}} \;=\; \sum_{\tau=2}^{\tau_{\max}} \frac{1}{\tau^4} \, K_{\mathcal{S}}^{\text{ind}}(\tau)^\top K_{\mathcal{S}}^{\text{ind}}(\tau), \qquad \text{RC}(\mathcal{S}) \;=\; \log_2 \det\!\big(I + G_{\mathcal{S}}\big), \qquad \text{RCD}(\mathcal{S}) \;=\; \frac{\text{RC}(\mathcal{S})}{|\mathcal{S}|}$$

with unified budget $|\mathcal{S}| = N + \|K_{\text{direct}}\|_F^2$ (reducing identically to $N + |E|$ on unweighted directed graphs and to volume plus direct causal flux in continuous fields). Rather than smuggling in statistical or nonlinear "complexity", `RCD v0.1` remains strictly relational: hubs score high, rigid rank-1 crystals decay as $1/N \to 0$, disjoint subsystems are strictly additive in $\text{RC}$, and local maxima of $\text{RCD}$ over spacetime tubes (position, shape, and velocity) define a unified **Option A $\to$ Option B** recursive hierarchy of motifs.

We test `RCD v0.1` across eight physical and dynamical benchmarks—including exact scale invariance, observational estimation under confounding, a continuous 2D Gray–Scott reaction–diffusion PDE ($r = +0.9664$, $19.2\times$ band-to-background contrast), binary Conway's Game of Life (where Option A automatically recovers the exact glider velocity vector $(+0.25, +0.25)$), and three published Michael Levin lab datasets (ranking #1 across all graph predictors on size-controlled GRN `memory_fraction`, $\rho = +0.4521$ on associative-learning `synergy.shift`, and cleanly separating `InsertionSort` $>$ `BubbleSort` $>$ `SelectionSort` on live cell-sorting trajectories). We also report explicit negative/caveat findings and open problems for `v0.2+`.

---

## 1. Motivation: Purely Relational Density vs. Generic Complexity

A common pitfall when generalizing graph measures to physical spacetime is drifting into a synonym for generic *statistical* or *edge-of-chaos* complexity—requiring nonlinearity, high algorithmic description length, or chaotic criticality by fiat.

`RCD v0.1` explicitly avoids this. In Dynamical Motif Systems Theory (DMST), RCD is **purely relational**:

- **Complexity** asks how hard a system is to describe or how nonlinear its computation is. A simple hub has *low* algorithmic complexity; a turbulent fluid has *high* complexity.
- **RCD** asks how densely non-redundant **indirect** causal pathways weave through a system per unit of direct parts and links. A hub has *high* RCD because $N$ direct links generate $\binom{N}{2}$ indirect 2-step causal pathways; a rigid rock has *low* RCD not because it is linear, but because all $N$ atoms carry the same redundant rank-1 shift.

---

## 2. Formal Definition (`RCD v0.1`)

### 2.1 Candidate Spacetime Tube
At a chosen coarse-graining scale $(\Delta x, \Delta t)$, let a candidate system be a spacetime tube

$$\mathcal{S} \;=\; \bigcup_{\tau=0}^{\tau_{\max}} S_{t+\tau}$$

with $N = |S|$ spatial cells per slice (allowing a co-moving/tilted spatial window $S_{t+\tau}$ for moving objects) and local state field $\phi(x, t)$.

### 2.2 Indirect Interventional Causal Operator
Define causality interventionally: sending a local perturbation at $(x, t)$ that updates a future state at $(y, t+\tau)$ while holding the exterior $\partial\mathcal{S}$ fixed. For each indirect lag $\tau \in \{2, \dots, \tau_{\max}\}$ (default $\tau_{\max} = 6$), define the indirect response matrix $K_{\mathcal{S}}^{\text{ind}}(\tau) \in \mathbb{R}^{N \times N}$:

$$K_{\mathcal{S}}^{\text{ind}}(\tau)_{y, x} \;=\; \begin{cases} 0 & \text{if } x = y \text{ or } (x, y) \text{ are directly 1-step linked,} \\[6pt] \left.\dfrac{\partial \phi(y, t+\tau)}{\partial \phi(x, t)}\right|_{\text{do}(\phi(x,t)),\, \partial\mathcal{S}\text{ fixed}} & \text{otherwise.} \end{cases}$$

Across domains, the exact same operator instantiates as:
- **Continuous PDEs / ODEs:** numerical or analytical interventional Jacobian $J_\tau(\phi)$ (stacked across species if vector-valued).
- **Binary / discrete cellular automata:** exact bit-flip sensitivity $\Delta \phi(y, t+\tau) \mid \text{do}(\text{flip } x)$.
- **Discrete directed graphs (Level $k \ge 1$):** directed **non-backtracking** walk matrices $B_\tau$ (forbidding immediate $u \to v \to u$ reversals).
- **Observational estimator (when interventions are unavailable):** regularized multivariate lagged operator $\widehat{K}(\tau)$ estimated from passive trajectories $\phi(x, t)$.

### 2.3 Extensive $\text{RC}$, Unified Budget $|\mathcal{S}|$, and Intensive $\text{RCD}$
Weight each indirect lag $\tau$ by $1/\tau^2$ and form the symmetric positive-semidefinite indirect causal Gram operator (so opposite-sign paths across lags do not cancel):

$$G_{\mathcal{S}} \;=\; \sum_{\tau=2}^{\tau_{\max}} \frac{1}{\tau^4} \, K_{\mathcal{S}}^{\text{ind}}(\tau)^\top K_{\mathcal{S}}^{\text{ind}}(\tau)$$

Let $\sigma_1^2, \dots, \sigma_N^2 \ge 0$ be the eigenvalues of $G_{\mathcal{S}}$. Define:

$$\text{RC}(\mathcal{S}) \;=\; \log_2 \det\!\big(I + G_{\mathcal{S}}\big) \;=\; \sum_{i=1}^{N} \log_2\!\big(1 + \sigma_i^2\big) \quad [\text{bits}]$$

$$|\mathcal{S}| \;=\; N + \big\|K_{\text{direct}}^{\text{off-diag}}\big\|_F^2, \qquad \text{RCD}(\mathcal{S}) \;=\; \frac{\text{RC}(\mathcal{S})}{|\mathcal{S}|}$$

Note that on any unweighted $0/1$ directed graph with adjacency matrix $A$, $\|A^{\text{off-diag}}\|_F^2 = |E|$, so the unified budget $|\mathcal{S}|$ reduces identically to $N + |E|$ (points plus direct relations), while in continuous spacetime it equals spatial volume plus squared direct causal flux.

### 2.4 Option A $\to$ Option B Recursive Hierarchy
`RCD v0.1` unifies boundary discovery (**Option A**) and motif-level coarse-graining (**Option B**) into a single recursive loop:

1. **Level 0 (raw spacetime):** Evaluate $\text{RCD}(\mathcal{S})$ across candidate spacetime tubes $\mathcal{S}$ (position, shape, and velocity). Local maxima of $\text{RCD}(\mathcal{S})$—tubes whose internal relational density exceeds both their padded surroundings and their sub-partitions—define the **Level-1 motifs** $\{\mathcal{S}_a\}$.
2. **Level $k \to k+1$:** Treat the discovered Level-$k$ tubes $\{\mathcal{S}_a\}$ as points and their cross-boundary interventional operators as direct links, then apply the exact same $\text{RC}$ / $\text{RCD}$ operator to discover Level-$(k+1)$ composite systems.

### 2.5 Alignment with DMST Axioms
1. **Invariance:** $\log_2 \det(I + G_{\mathcal{S}})$ depends only on the singular spectrum of the indirect causal operator (invariant under cell relabeling and orthogonal basis changes).
2. **Recursion:** Option A $\to$ B applies the identical measure at every level.
3. **Additivity & Beat-the-Parts:** For disjoint uncoupled tubes $\mathcal{S} = A \sqcup B$, $G_{A \sqcup B}$ is block-diagonal, so $\text{RC}(A \sqcup B) = \text{RC}(A) + \text{RC}(B)$ exactly (and $e^{\Delta \text{RC}}$ factorizes). Non-redundant cross-coupling makes $\text{RC}(A \cup B) > \text{RC}(A) + \text{RC}(B)$ (super-additive); redundant rank-1 coupling is sub-additive ($\log(1 + cN)/N \to 0$).
4. **Natural Unit:** A single independent indirect causal channel of unit strength ($\sigma = 1$) contributes exactly $\log_2(1 + 1) = 1$ bit.

---

## 3. Physical & Dynamical Benchmarks

All results in Sections 3.1–3.7 are reproduced directly by `python3 scripts/rcd_v0_1/run_benchmarks.py`.

### 3.1 Uniform-Gain Spacetime Regimes ($N = 20$, local link gain $c = 0.5$)

| System ($N = 20$) | $\text{RC}$ (bits) | $|\mathcal{S}| = N + \|K_1\|_F^2$ | $\text{RCD}$ | Eff. Rank |
|---|---:|---:|---:|---:|
| Thermal gas (damped $0.12$) | `0.0007` | `20.55` | `0.00003` | `12.98` |
| Open 1D ray (conveyor belt, $c=0.5$) | `0.1063` | `24.75` | `0.00430` | `18.00` |
| Rigid rock (rank-1, normalized) | `0.1075` | `20.95` | `0.00513` | `1.11` |
| Resonant 1D ring ($c=0.5$) | `0.2551` | `30.00` | `0.00850` | `13.79` |
| Active feedback web ($c=0.5$) | `0.4343` | `30.38` | `0.01430` | `6.67` |
| Star hub (1-scalar center, $c=0.5$) | `4.4529` | `29.50` | `0.15094` | `1.11` |
| 3-core multi-channel hub ($c=0.5$) | `5.0011` | `33.25` | `0.15041` | `1.73` |

### 3.2 Rigid Rock Decay vs. Exact 1D Scale Invariance
- **Rigid rock (normalized rank-1):** As $N = 10 \to 20 \to 40 \to 80 \to 200$, $\text{RCD}$ decays as $1/N$: `0.009389` $\to$ `0.005131` $\to$ `0.002685` $\to$ `0.001374` $\to$ `0.000557`.
- **1D ring spatial refinement ($c = 0.45$):** Across $N = 10, 20, 40, 80$, $\text{RC}$ scales strictly extensively (`0.0806`, `0.1612`, `0.3224`, `0.6449`), giving **exact intensive scale invariance**: $\text{RCD} = 0.005739, 0.005737, 0.005737, 0.005737$.

### 3.3 Exact Additivity & Option A $\to$ B Two-Level Recursion
- **Parallel uncoupled cables ($A \sqcup B$):** $\text{RC}(A \sqcup B) = 0.0717$ vs. $2\,\text{RC}(A) = 0.0717$ ($\text{diff} = 0.00 \times 10^0$).
- **Coupled across boundary ($A \leftrightarrow B$):** $\text{RC} = 0.1951$ (beat-the-parts excess $= +0.1233$ bits).
- **Two-level recursion (4 clusters `[1,6]`, `[9,14]`, `[17,22]`, `[25,30]` in a 32-cell thermal gas with weak inter-cluster signaling $0.25$):** Level-0 Option A swept all candidate intervals and recovered all 4 exact motif boundaries (`RCD_0 = 0.01367` each); Level 1 then detected the 4-motif macro-web (`RC_1 = 0.00141` bits, `RCD_1 = 0.00033`).

### 3.4 Observational Estimator & Confounder Resistance
- On a noisy passive nonlinear `tanh` trajectory ($T = 5000$, two 6-cell clusters `[1,6]` and `[11,16]` in gas, zero interventions), regularized Ridge estimation + Option A recovered the exact top-2 boundaries `[11,16]` (`0.00396`) and `[1,6]` (`0.00384`).
- On an uncoupled thermal gas driven by a strong shared external AR(1) clock, naive lag-2 correlation was fooled (`RCD = 0.2082`), while multivariate observational estimation returned **`RCD = 0.0000`**.

### 3.5 Nonlinear `tanh` Field (True Numerical Interventional Jacobian)
Without any nonlinearity term in the RCD formula, perturbing a saturating `tanh` small-world field across gains $g$ produces a natural inverted-U:
- Subcritical gas ($g = 0.3$): `RCD = 0.00028`
- Mild active ($g = 0.8$): `RCD = 0.01078`
- **Critical / active ($g = 1.2$):** **`RCD = 0.01271`** (peak)
- Strongly active ($g = 2.0$): `RCD = 0.00325`
- Saturated chaos ($g = 5.0$): `RCD = 0.00035`
- Synchronized rank-1 lock-in: `RCD = 0.00000`

### 3.6 Continuous 2D Gray–Scott Reaction–Diffusion PDE
On a $24 \times 24$ periodic 2D grid with a sliding $5 \times 5$ interventional spacetime tube (no prior boundaries):

| 2D PDE Regime | Mean $\text{RCD}$ | Max $\text{RCD}$ |
|---|---:|---:|
| Pure 2D diffusion (heat equation) | `0.00092` | `0.00092` |
| Uniform dead equilibrium ($u=1, v=0$) | `0.00019` | `0.00019` |
| **Self-maintaining Turing bands** ($F=0.030, k=0.060$) | **`0.00267`** | **`0.00565`** |
| Chaotic pulsing waves ($F=0.022, k=0.051$) | `0.00360` | `0.00490` |

On the Turing-band field, the Option-A $\text{RCD}(x, y)$ map correlates with the physical activator field $V(x, y)$ at **Pearson $r = +0.9664$**, with a **19.2$\times$** band-to-background contrast ratio.

### 3.7 Binary Conway's Game of Life & Moving World-Tube Velocity Discovery
Using exact bit-flip interventional sensitivity over lags $\tau = 2 \dots 6$ ($5 \times 5$ tube on a $16 \times 16$ torus):

| GoL Structure | $\text{RC}$ (bits) | $\text{RCD}$ (/25) | Eff. Rank |
|---|---:|---:|---:|
| Empty space | `0.0000` | `0.00000` | `0.00` |
| Chaotic GoL soup | `2.8434` | `0.11373` | `3.59` |
| Static $2 \times 2$ block | `3.5446` | `0.14178` | `3.31` |
| Period-2 blinker | `4.7392` | `0.18957` | `4.72` |
| Glider (stationary box, $v = (0, 0)$) | `4.8284` | `0.19314` | `7.51` |
| **Glider (co-moving tube, $v = (+0.25, +0.25)$)** | **`5.0617`** | **`0.20247`** | **`6.35`** |
| Glider (wrong-way tube, $v = (-0.25, -0.25)$) | `3.8297` | `0.15319` | `4.45` |

Sweeping all 16 candidate world-tube velocities $v \in \{-0.25, 0, +0.25, +0.50\}^2$ with a tight $3 \times 3$ tube ($\tau_{\max} = 8$), Option A selected **`v = (+0.25, +0.25)`** (`RCD = 0.11662`) as the #1 global maximum—automatically discovering the exact spacetime velocity of a Conway glider.

### 3.8 Preliminary Reflection-Positivity Check (6-Node Lattice)
On a 6-node time-symmetric lattice (256 configurations), the Osterwalder–Schrader reflection matrix $M_{ab} = \sum_c e^{\beta\,\text{RC}(a, b, c)}$ failed at $\beta = 0.5$ ($\lambda_{\min} = -5.79 \times 10^{-8}$) and **passed** (strictly PSD) at the natural weight $\beta = \ln 2$ ($W = 2^{\text{RC}} = \det(I + G)$, $\lambda_{\min} = +1.65 \times 10^{-6}$), $\beta = 1.0$ ($+6.37 \times 10^{-6}$), and $\beta = 2.0$ ($+4.00 \times 10^{-5}$).

---

## 4. Tests on Michael Levin Lab Datasets

Reproduced by `python3 scripts/rcd_v0_1/run_levin_benchmarks.py`.

### 4.1 Biswas, Manicka, Hoel & Levin (2021) — 35 BioModels GRNs
Using non-backtracking walks (`rcd_v01_nb`, unified budget $N + |E|$):

| Predictor | $\rho(\text{total\_memory})$ | $\rho(\text{n\_types})$ | $\rho(\text{memory\_fraction})$ | AUROC (assoc) |
|---|---:|---:|---:|---:|
| **`rcd_v01_nb` (RCD v0.1)** | `+0.7241` | `+0.4124` | **`+0.2822`** (#1) | `0.6232` |
| **`rc_v01_nb` (extensive RC)** | **`+0.7869`** | `+0.4519` | `+0.2630` | **`0.6667`** |
| `old_rcd` (simple paths) | `+0.7421` | `+0.4667` | `+0.2491` | `0.6630` |
| `n_nodes` | `+0.9180` | `+0.5212` | `+0.2784` | `0.7246` |
| `n_edges` | `+0.8086` | `+0.5364` | `+0.2512` | `0.7591` |
| `mean_degree` | `+0.3907` | `+0.3205` | `+0.2584` | `0.6957` |
| `density` | `-0.5293` | `-0.3183` | `-0.0397` | `0.4330` |
| `largest_scc` | `+0.5653` | `+0.3437` | `+0.2013` | `0.5580` |

`rcd_v01_nb` ranks **#1 across all predictors on size-controlled `memory_fraction`** (`+0.2822`), while extensive `rc_v01_nb` outperforms `old_rcd` on both `total_memory` (`+0.7869` vs. `+0.7421`) and `AUROC(assoc)` (`0.6667` vs. `0.6630`) in polynomial time.

### 4.2 Pigozzi, Goldstein & Levin (2025, *Communications Biology*) — 11 Matched BioModels (808 Circuits)
Across the 11 BioModels overlapping `graphs.json` (model medians):
- `synergy.shift` (associative learning synergy gain): $\rho = +0.4521$ (vs. `+0.4338` for `old_rcd`)
- `synergy.test`: $\rho = +0.2466$ (vs. `+0.1918`)
- `redundancy.relax`: $\rho = -0.1461$
- `integrated.relax` ($\Phi$): $\rho = -0.2968$

### 4.3 Zhang, Goldstein & Levin (2023/2024) — Live `cell_research` Sorting Trajectories
Observational `RCD v0.1` applied directly to 18-cell live sorting trajectories (5 seeds each):

| Algotype / Condition ($n = 18$) | $\text{RC}$ (bits) | $\text{RCD}$ | Eff. Rank |
|---|---:|---:|---:|
| SelectionSort (intact) | `0.0341` | `0.00150` | `1.43` |
| Chimeric Bubble + Selection | `0.0487` | `0.00200` | `3.21` |
| BubbleSort + frozen wall (pos 9) | `0.0573` | `0.00215` | `3.61` |
| BubbleSort (intact) | `0.0737` | `0.00284` | `2.95` |
| **InsertionSort (intact)** | **`0.7234`** | **`0.02220`** | **`8.16`** |

`InsertionSort` scores nearly an order of magnitude above `BubbleSort` and $15\times$ above `SelectionSort`, matching its cascading multi-cell shift propagation vs. `SelectionSort`'s single direct swaps; chimeric `Bubble + Selection` lands cleanly in between; converged sorted equilibrium drops to `0.00000`.

---

## 5. Explicit Limitations & Open Problems (`v0.2+`)

1. **Lag kernel $1/\tau^2$ and cutoff $\tau_{\max} = 6$:** Inherited from the earlier graph RCD working definition; still a convention rather than derived from first principles or a continuous-time decay kernel.
2. **Reflection positivity:** Passing on a 6-node time-symmetric lattice at $\beta = \ln 2$ ($W = \det(I+G)$) is a necessary sanity check, not a general proof (and $\beta = 0.5$ failed by $-5.8 \times 10^{-8}$).
3. **True biological ODE Jacobians:** Generic all-activating Hill-kinetics ODEs simulated on the 35 BioModels topologies saturated high-in-degree hubs ($\rho = +0.3928$ vs. `+0.7241` topology). True continuous-ODE GRN validation requires the published SBML signs and rate constants from BioModels.
4. **Short-sample observational estimation:** On short trajectories ($T = 85$, $N = 18$, e.g., a single frozen-wall sorting run), Ridge regression can pick up finite-sample false cross-links; passive estimation requires $T \gg N^2$ or explicit sparsity penalties.
5. **Regular 2D lattice diamond paths:** At equal degree and local gain, a regular 2D lattice slightly beat a randomly rewired 2D graph (`0.0048` vs. `0.0038`) due to constructive 2-step diamond interference vs. $1/\tau^2$ attenuation of longer rewired paths.

---

## References

- Biswas, S., Manicka, S., Hoel, E., & Levin, M. (2021). Gene regulatory networks exhibit several kinds of memory: quantification of memory in biological and random transcriptional networks. *iScience*, 24(3), 102131.
- Pigozzi, F., Goldstein, A., & Levin, M. (2025). Associative learning in gene regulatory networks. *Communications Biology*.
- Zhang, T., Goldstein, A., & Levin, M. (2024). Classical sorting algorithms as a model of morphogenesis: self-sorting arrays reveal unexpected competencies in a minimal model of basal intelligence. *Adaptive Behavior*.
- DMST World Model records: `DMST_WM/hypotheses.jsonl` (`sha256:155eb616...`), `DMST_WM/observations.jsonl` (`sha256:33795c98...`).
