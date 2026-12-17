# Iterated Dynamics Spaces ($D^0, D^1, D^2, \dots, D^n$): Formal Definitions, Rewrite Metrics, Motif Promotion, and Bisimulation Theorems

**Author:** David Soussana — Dynamical Motif Systems Institute ([dmsinstitute.org](https://dmsinstitute.org))  
**Status:** Core DMST Formalization (2026-12-15) · Repository: [`DMSI/dmst-wm`](https://git.dmsinstitute.org/DMSI/dmst-wm) (GitHub mirror: [`dms-institute/dmst-wm`](https://github.com/dms-institute/dmst-wm))  
**Lean 4 Verification:** [`scripts/iterated_dynamics/IteratedDynamicsSpace.lean`](../scripts/iterated_dynamics/IteratedDynamicsSpace.lean) (13 core theorems), [`scripts/iterated_dynamics/D1QuantumPatterns.lean`](../scripts/iterated_dynamics/D1QuantumPatterns.lean) (6 finite quantum-$D^1$ theorems), and [`scripts/iterated_dynamics/PositiveGeometryQuotient.lean`](../scripts/iterated_dynamics/PositiveGeometryQuotient.lean) (8 positive-geometry / Amplituhedron quotient theorems; all pure Lean 4 core, zero `sorry`, zero custom axioms)  
**Executable Reference:** [`scripts/iterated_dynamics/iterated_dynamics_demo.py`](../scripts/iterated_dynamics/iterated_dynamics_demo.py), [`scripts/iterated_dynamics/d1_quantum_patterns_demo.py`](../scripts/iterated_dynamics/d1_quantum_patterns_demo.py), [`scripts/iterated_dynamics/positive_geometry_quotient_demo.py`](../scripts/iterated_dynamics/positive_geometry_quotient_demo.py)  
**Related DMST Definitions:** `DMST_WM/definitions/dmst.jsonl` (`d_spaces`, `iterated_dynamics_space`, `goal`, `relational_operator`, `loop_removal`), [`papers/rcd-v0.2-definition.md`](rcd-v0.2-definition.md)

---

## 1. Purpose and Scope

In `DMST_WM`, **iterated dynamics spaces** ($D^0, D^1, D^2, \dots, D^n$) are introduced informally as a hierarchy where $D^0$ is base points with shortest-path distance, $D^1$ is realized ordered paths with merge/diverge rewrite distance, $D^2$ is collections of paths (including **goals** and flow-reshaping policies), and **motif promotion** abstracts stable patterns at level $k$ into single entities at level $k+1$.

This document gives a **domain-agnostic mathematical formalization** of that hierarchy, separates **machine-checked algebraic/combinatorial theorems** from **open problems**, and makes no empirical claims beyond the finite mathematical structures proved here.

---

## 2. Core Mathematical Definitions

### 2.1 Base Transition System ($D^0$) and Realized Path Space ($D^1$)
- **Level-$k$ Dynamics System:** A directed transition system $G = (V, E)$ with entity type $V$ and directed transition relation $E \subseteq V \times V$.
- **Realized Path Space $D^1(G)$:** The inductive family $\mathrm{Path}(G, u, v)$ of finite realized directed paths $(v_0 \to v_1 \to \dots \to v_\ell)$ with $(v_i, v_{i+1}) \in E$. Compatible paths compose by concatenation $\cdot : \mathrm{Path}(G, u, v) \times \mathrm{Path}(G, v, w) \to \mathrm{Path}(G, u, w)$ with length additive ($\operatorname{len}(p \cdot q) = \operatorname{len}(p) + \operatorname{len}(q)$).
- **Directed Quasimetric ($D^0$ distance):** $\mathrm{ReachableWithin}(G, k, u, v) \iff \exists\, p \in \mathrm{Path}(G, u, v),\; \operatorname{len}(p) \le k$.

### 2.2 Acyclicity After Loop Removal
- A **strict topological ranking** is a map $\operatorname{rank} : V \to \mathbb{N}$ such that $E(u, v) \implies \operatorname{rank}(u) < \operatorname{rank}(v)$. This is the algebraic certificate produced by DMST `loop_removal` (condensing strongly connected components into a DAG), ensuring compatibility with nilpotent resolvents such as [`RCD v0.2`](rcd-v0.2-definition.md).

### 2.3 Symmetric Rewrite Distance on $D^k$ ($k \ge 1$)
- Given any elementary rewrite relation $\mathcal{R} \subseteq X \times X$ on a level-$k$ space $X$ (such as vertex merge/diverge or 2-cell/diamond subpath replacement in $D^1$), define $\mathrm{RewritesIn}(\mathcal{R}, n, x, y)$ inductively as reachability from $x$ to $y$ in $n$ forward or backward $\mathcal{R}$-steps. The minimum such $n \in \mathbb{N} \cup \{\infty\}$ is the **rewrite distance** $d_{\mathcal{R}}(x, y)$.

### 2.4 Motif Promotion ($\Pi : D^k \to D^{k+1}$) and Bisimilar Promotion
- **Motif Promotion:** A projection $\pi : V \to W$ between $G = (V, E_G)$ and $H = (W, E_H)$ is a *motif promotion* if every concrete transition either stays inside one motif or induces an abstract interface transition:
  $$E_G(u, v) \implies \pi(u) = \pi(v) \;\lor\; E_H(\pi(u), \pi(v)).$$
- **Bisimilar (Dynamics-Preserving) Promotion:** A motif promotion $\pi$ additionally satisfies **forward path lifting (bisimulation)** (Park 1981) if every abstract transition from $\pi(u)$ is realizable from $u$:
  $$E_H(\pi(u), m') \implies \exists\, v \in V,\; E_G(u, v) \land \pi(v) = m'.$$

### 2.5 $D^1$ Holonomy Functors and $D^2$ Goals
- **Path Holonomy ($D^1 \to A$):** Given any group $A$ (e.g., $U(1)$, $SU(2)$, $SU(3)$) and link connection $U : E \to A$, the ordered edge product $W(p) = \prod_{e \in p} U(e)$ defines a functor on $D^1(G)$ satisfying $W(p \cdot q) = W(p) W(q)$.
- **Points in $D^2$ (Goals):** A goal $g \in D^2(G, u, v)$ is a predicate (collection) over realized paths $\mathrm{Path}(G, u, v) \to \mathrm{Prop}$. A policy/flow realization $\Phi \subseteq \mathrm{Path}(G, u, v)$ **achieves** $g$ iff $\forall p,\; \Phi(p) \implies g(p)$. Two compatible $D^2$ subgoals compose sequentially via $D^1$ path concatenation:
  $$(g_1 ; g_2)(r) \;\iff\; \exists\, p, q,\; g_1(p) \land g_2(q) \land r = p \cdot q.$$

---

## 3. Machine-Checked Lean 4 Theorems

All 13 theorems below are verified in [`scripts/iterated_dynamics/IteratedDynamicsSpace.lean`](../scripts/iterated_dynamics/IteratedDynamicsSpace.lean) under Lean 4.33.0 with **zero `sorry` and zero custom axioms**:

| Theorem | Lean Identifier | Exact Statement |
|---|---|---|
| **1. $D^1$ Path Algebra** | `Path.append_assoc`, `Path.append_nil`, `Path.len_append` | Realized paths form a free category with associative composition and additive length. |
| **2. Loop-Removal Bound** | `dag_path_length_bound`, `dag_no_nontrivial_cycle` | On any ranked DAG, $\operatorname{rank}(u) + \operatorname{len}(p) \le \operatorname{rank}(v)$, so every closed path has length `0`. |
| **3. Rewrite Metric Laws** | `RewritesIn.trans`, `RewritesIn.symm`, `RewritesIn.zero_iff` | Rewrite reachability on any $D^k$ satisfies exact triangle inequality, symmetry, and $d_{\mathcal{R}}(x,y) = 0 \iff x = y$. |
| **4. 1-Lipschitz Contraction** | `promotion_nonexpanding` | Every motif promotion $\pi : D^k \to D^{k+1}$ is non-expanding: $d_{k+1}(\pi(u), \pi(v)) \le d_k(u, v)$. |
| **5A. Exact Path Lifting** | `bisimulation_lifts_paths` | Under a bisimilar promotion $\pi$, every abstract path $q$ in $D^{k+1}$ lifts to a concrete path $p$ in $D^k$ from *any* $u_0 \in \pi^{-1}(m_0)$ with $\operatorname{len}(p) = \operatorname{len}(q)$. |
| **5B. Exact Fiber Distance** | `bisimulation_exact_fiber_reachability` | Under a bisimilar promotion $\pi$, $\mathrm{ReachableWithin}_H(k, \pi(u_0), m) \iff \exists v \in \pi^{-1}(m),\; \mathrm{ReachableWithin}_G(k, u_0, v)$ — ruling out phantom (unrealizable) shortcuts identically. |
| **6. Tower Functoriality** | `BisimilarPromotion.comp` | The composition $\pi_2 \circ \pi_1 : D^k \to D^{k+2}$ of two bisimilar promotions is bisimilar and preserves contraction $d_{k+2} \le d_{k+1} \le d_k$. |
| **7. $D^1$ Holonomy Flatness** | `holonomy_diamond_invariant_iff_flat` | Replacing subpath $\alpha$ by co-terminal $\beta$ inside $p_{\text{pre}} \cdot \alpha \cdot p_{\text{post}}$ leaves path holonomy invariant iff the 2-cell loop holonomy satisfies $W(\alpha) W(\beta)^{-1} = 1$. |
| **8. $D^2$ Goal Algebra** | `goal_refinement_monotone`, `goal_sequential_composition` | Goal refinement ($g_1 \subseteq g_2$) is monotone in achieving policies, and achieving subgoals $g_1, g_2$ composes to achieve $g_1 ; g_2$. |

---

## 4. Worked Finite Computational Verification

Running [`scripts/iterated_dynamics/iterated_dynamics_demo.py`](../scripts/iterated_dynamics/iterated_dynamics_demo.py) verifies the theorems constructively on concrete finite transition systems:

1. **$D^1$ Diamond-Rewrite Metric & Holonomy Flatness (3×3 causal lattice, $|D^1(0\to 8)| = 6$ paths, 6 elementary diamond rewrites, diameter 4):**
   - All metric axioms (`refl`, `symm`, `zero_iff_eq`, `triangle`) hold across all $6^3 = 216$ triples.
   - Pure-gauge flat $U(1)$ connection: $\max|W(p) - W(p')| = 3.33\times 10^{-16}$ across diamond rewrites.
   - Constant plaquette flux $B = 0.7$: $|W(p) - W(p')| = 0.685796 = |e^{iB} - 1|$ identically on every diamond rewrite.
2. **Minimum Information to Preserve Higher-Order Dynamics (10-state asymmetric two-goal DAG):**
   - A lossy 6-motif quotient (`2.58 bits`) remains 1-Lipschitz (`True`) but introduces **`2` phantom shortcuts** (`exact_fiber = 30/32`)—paths reachable in the quotient that do not lift to concrete trajectories.
   - Partition refinement (Paige & Tarjan 1987) computes the exact **coarsest bisimilar promotion** (`8` motifs, **`3.00 bits`**), achieving **`0` phantom shortcuts** (`exact_fiber = 30/30`). The exact minimum information cost to eliminate phantom planning in this system is `+0.415 bits` above the lossy quotient.
3. **3-Level Composed Tower ($D^0 \to M_1 \to M_2$):**
   - Composing the coarsest bisimulation $\pi_1 : D^0 \to M_1$ (`8` motifs) with a second terminal-goal bisimulation $\pi_2 : M_1 \to M_2$ (`6` motifs) yields a bisimilar map $\pi_2 \circ \pi_1 : D^0 \to M_2$ with `0` phantom shortcuts (`exact_fiber = 26/26`) and exact contraction $d_2 \le d_1 \le d_0$ on all 30 reachable pairs.

---

## 5. Application: Quantum Interference, Entanglement, and Decoherence as $D^1$ Patterns

Sections 2–4 are purely domain-agnostic. Here we apply the exact same $D^0 / D^1 / D^2$ definitions to finite discrete quantum propagation (e.g., the Hasse resolvent $G_R$ and Sorkin–Johnston vacuum $W_{\text{SJ}}$ on a causal DAG) to make precise **which quantum phenomena live at which dynamics level**, and **where the purely positive-weight $D^0/D^1$ hierarchy stops**.

### 5.1 Level Assignment (Exact Finite Correspondence)

| Quantum Concept | Iterated Dynamics Level | Mathematical Object |
|---|---|---|
| Events / outcomes / classical configs | **$D^0$** | Vertices $v \in V$ of the base transition graph $G = (V, E)$. |
| Retarded propagator & path amplitudes | **$D^1$** | Weighted sum over realized paths $G_R(u,v) = \sum_{\gamma \in D^1(u,v)} \mathcal{A}(\gamma)$. |
| Quantum interference | **$D^1 \times D^1$** | Cross-path term $2\operatorname{Re}(\mathcal{A}(\gamma_1)^*\mathcal{A}(\gamma_2))$ inside $|\mathcal{A}(\gamma_1) + \mathcal{A}(\gamma_2)|^2$ (Theorem `Q5`). |
| Bipartite pure state on $V = A \sqcup B$ | **$D^2$** (weighted $D^1(A) \times D^1(B)$) | Joint amplitude matrix $\Psi(\gamma_A, \gamma_B)$ over pairs of subsystem paths. |
| Entanglement | **Non-factorizable $D^1 \times D^1$ motif** | Non-vanishing $2\times 2$ Plücker minors $M_{a_1 a_2; b_1 b_2} = \Psi(a_1, b_1)\Psi(a_2, b_2) - \Psi(a_1, b_2)\Psi(a_2, b_1) \ne 0$ (Theorems `Q2`, `Q3`). |
| Decoherence / subsystem mixing | **Lossy promotion $\pi_A : D^1(A)\times D^1(B) \to D^1(A)$** | Tracing out $B$ loses purity ($1 - \operatorname{Tr}\rho_A^2 > 0$) iff a $2\times 2$ Plücker minor is nonzero (`Q3`), directly mirroring classical non-bisimilar motif promotion creating phantom shortcuts (Theorem `5B`). |

### 5.2 Machine-Checked Finite Algebraic Theorems (`D1QuantumPatterns.lean`)

All 6 theorems below are verified in [`scripts/iterated_dynamics/D1QuantumPatterns.lean`](../scripts/iterated_dynamics/D1QuantumPatterns.lean) under Lean 4.33.0 with **zero `sorry` and zero custom axioms**:

| Theorem | Lean Identifier | Exact Finite Statement |
|---|---|---|
| **Q1. Cross-$D^1$ Coupling Necessity** | `Q1_block_diag_resolvent_decoupled` *(0 axioms)* | If the link operator $L$ is block-diagonal across $V = A \sqcup B$ (zero $D^1$ paths crossing the cut), then the finite-$N$ Neumann resolvent $G_R = L \sum_{k=0}^n X^k$ remains strictly block-diagonal (zero cross-boundary propagation or SJ correlation). |
| **Q2. Factorized $D^1$ Minor Vanishing** | `Q2_product_d1_plucker_zero` | Any factorizable bipartite $D^1$ amplitude $\Psi(a,b) = \psi_A(a)\psi_B(b)$ has identically zero $2\times 2$ Plücker minor. |
| **Q3. Exact Purity = Plücker Obstruction** | `Q3_purity_lagrange_plucker_2x2`, `Q3_purity_zero_iff_plucker_zero_2x2` | For any $2\times 2$ real bipartite $D^1$ amplitude matrix $W$ with reduced operator $\rho_A = W W^\top$, $(\operatorname{Tr}\rho_A)^2 - \operatorname{Tr}(\rho_A^2) = 2(w_{00}w_{11} - w_{01}w_{10})^2$. Thus purity loss under trace-out vanishes **iff** the $2\times 2$ $D^1$ path-pair Plücker minor vanishes. |
| **Q4. Classical Positive-Weight CHSH Ceiling** | `Q4_classical_chsh_exact_two` *(0 axioms)* | For every deterministic local assignment $a, a', b, b' \in \{-1, +1\}$, $(ab + ab' + a'b - a'b')^2 = 4$, so every positive-weight convex mixture over local $D^0$ or positive-weight $D^1$ paths obeys $|S_{\text{CHSH}}| \le 2$ (Bell 1964; Clauser et al. 1969). |
| **Q5. $D^1 \times D^1$ Interference Cross-Term** | `Q5_d1_interference_cross_term` | $(x + y)^2 = x^2 + y^2 + 2xy$: non-additivity of squared path sums lives strictly on pairs of distinct $D^1$ paths. |

### 5.3 Finite Computational Checks (`d1_quantum_patterns_demo.py`)

Running [`scripts/iterated_dynamics/d1_quantum_patterns_demo.py`](../scripts/iterated_dynamics/d1_quantum_patterns_demo.py) verifies all three mechanisms numerically:

1. **Causal-set bipartition $V = A \sqcup B$ ($N = 80$, 3+1D Minkowski diamond):**
   - **Disconnected $D^1$** ($L = L_A \oplus L_B$, zero cross-cut paths): $\|W_{AB}\|_F = 4.60 \times 10^{-15}$, $S_{\text{SJ}}(A) = 0.000000$ (matching Theorem `Q1`).
   - **Common-past $D^1$ V-fork** (zero direct $A \leftrightarrow B$ links, only a shared causal past $Z \to A$ and $Z \to B$): $\|W_{AB}\|_F = 0.4336$, $S_{\text{SJ}}(A) = 0.3989$. Even purely spacelike-separated regions become SJ-entangled as soon as they share common-past $D^1$ path pairs ($x \leftarrow z \rightarrow y$).
   - **Full 3+1D cut:** $\|W_{AB}\|_F = 2.2220$, $S_{\text{SJ}}(A) = 1.6733$ with pure global vacuum $S_{\text{SJ}}(A \cup B) = 0.000000$.
2. **Exact Lagrange–Plücker identity $1 - \operatorname{Tr}(\rho_A^2) = \frac{1}{2}\sum_{a_1,a_2,b_1,b_2} |M_{a_1 a_2; b_1 b_2}|^2$:**
   - Verified to `< 1e-14` (`err = 0.00e+00` to `6.02e-34`) on $3\times 3$ product ($1-\operatorname{Tr}\rho_A^2 = 0$), $2\times 2$ partial (`0.307800`, $S_{\text{vN}} = 0.7015$ bits), $2\times 2$ Bell pair (`0.500000`, $S_{\text{vN}} = 1.0000$ bits), and random $4\times 4$ complex bipartite $D^1$ amplitudes (`0.615002`, $S_{\text{vN}} = 1.5351$ bits).
3. **Bell–CHSH boundary (positive-weight $D^0/D^1$ vs. $U(1)$-phased $D^1$):**
   - Exhaustive check of all 16 deterministic local assignments gives $|S_{\text{CHSH}}| = 2$ identically (matching `Q4`).
   - Adding $U(1)$ link holonomies $e^{i\phi_A}, e^{i\phi_B}$ (Theorem `7`) to two indistinguishable $D^1$ path pairs $(s_A, s_B)$ reproduces $E(\phi_A, \phi_B) = \cos(\phi_A + \phi_B)$ and hits Tsirelson's bound $S_{\text{CHSH}} = 2\sqrt{2} = 2.828427$.

### 5.4 Explicit Scope Boundary (What This Does *Not* Prove)

- **No derivation of the Born rule or complex Hilbert space from positive weights:** Theorem `Q4` proves the opposite—purely positive real weights on $D^0$ or $D^1$ (including plain `RCD v0.2`) **cannot** violate Bell–CHSH. Signed or complex $U(1)$ phases on $D^1$ paths and the quadratic amplitude-squared rule ($|\sum_\gamma \mathcal{A}(\gamma)|^2$) are **additional physical postulates** (or emergent from the antisymmetric commutator $i(G_R - G_R^\top)$ in SJ QFT), not automatic consequences of unsigned graph counting.
- **No claim of a new hidden-variable interpretation:** The $D^1$ path-pair formulation is an exact algebraic reorganization of standard finite-dimensional quantum kinematics (sum-over-histories / Sorkin–Johnston two-point functions / Plücker geometry of Segre varieties) inside the DMST $D^k$ hierarchy.

---

## 6. Application: Fake Paths, Total Positivity (`Gr_>=0`), and the Tree Amplituhedron

Postnikov's (2006) positive Grassmannian $\mathrm{Gr}_{\ge 0}(k, n)$—the direct building block of the tree Amplituhedron $\mathcal{A}_{n,k,m}$ (Arkani-Hamed & Trnka 2014) via $Y = C Z$—is parameterized by boundary $D^1$ path-sum matrices $M_G(i, j) = \sum_{\gamma \in D^1(s_i, t_j)} \prod_{e \in \gamma} w_G(e)$ on weighted planar DAGs $G$. Applying an acyclic motif promotion (vertex partition) $\pi : G \to H = G/\pi$ with inherited positive weights $w_H(a \to b) = \sum_{u \in a, v \in b} w_G(u \to v)$ (preserving boundary sources $S$ and sinks $T$ as singletons) yields an exact geometric link between **fake (phantom) $D^1$ paths** and **Positive Geometry**.

### 6.1 Exact Four-Phase Classification & Positivity-Preservation Criterion

**Theorem (Universal Positivity Preservation under Acyclic Motif Promotion).** Let $G$ be a finite planar DAG with ordered boundary sources $S$ and sinks $T$, and let $\pi : G \to H = G/\pi$ be any acyclic motif promotion keeping $S$ and $T$ distinct. Then the weight-inheriting quotient boundary matrix $M_H(w_G)$ is totally non-negative ($C_H \in \mathrm{Gr}_{\ge 0}(k, n)$, hence $Y_H = C_H Z \in \mathcal{A}_{n,k,m}$ for all totally positive external kinematics $Z$) **for every strictly positive edge weighting $w_G > 0$** **if and only if** $H$ contains **no odd-permutation vertex-disjoint $r$-tuple of $D^1$ boundary paths** ($2 \le r \le k$).

*Proof sketch (why correlated inherited weights $w_H(w_G)$ cannot rescue a crossing):*
- ($\Leftarrow$) By the Lindström–Gessel–Viennot (LGV) lemma (Lindström 1973; Gessel & Viennot 1985), every $r \times r$ minor of $M_H$ is a positive sum of weights of vertex-disjoint $r$-tuples when no odd-permutation tuple exists, so all minors remain $\ge 0$ for all $w_G > 0$.
- ($\Rightarrow$) If $H$ contains an odd-permutation vertex-disjoint $r$-tuple $(p_1, \dots, p_r)$ from $I$ to $J$ ($\operatorname{sgn}\sigma = -1$), its edges $F = \bigcup_t E(p_t)$ are pairwise disjoint simple paths in $H$. Picking one concrete preimage edge $\tilde{e} \in E(G)$ for each $e \in F$ (automatically distinct in $G$), setting $w_G(\tilde{e}) = 1$ and $w_G(e') = \varepsilon > 0$ on all other edges of $G$ gives $M_H[I, J](w_G(\varepsilon)) = P_\sigma + O(\varepsilon)$, so $\det M_H[I, J] = -1 + O(\varepsilon) < 0$ (exiting $\mathrm{Gr}_{\ge 0}$). For $k = 2$, Cauchy–Binet on the cyclic Amplituhedron bracket gives $\langle Y_H, Z_0, Z_1 \rangle = -\langle 0, 1, 2+a, 2+b \rangle + O(\varepsilon) < 0$, ejecting $Y_H = C_H Z$ from $\mathcal{A}_{n,2,2}$ for **every** totally positive $Z$.

Every acyclic motif promotion of a planar Postnikov DAG falls into one of **four geometric phases**:

1. **Phase I (Exact weighted bisimulation, 0 fake paths):** $A_G P = P A_H \implies M_H = M_G$ identically (`PG1`), preserving the exact point $Y$, positroid cell, and canonical form $\Omega(Y)$.
2. **Phase II (Non-crossing, non-pinching lossy promotion):** Non-crossing fake paths exist and move $Y$, but all Plücker minors remain strictly $> 0$ (stays in the top cell of $\mathrm{Gr}_+(k, n)$ and $\mathcal{A}_{n,k,2}$).
3. **Phase III (Non-crossing bottleneck pinch):** Zero crossing fake paths (total positivity preserved), but pinching a vertex-disjoint path pair collapses specific Plücker minors to **exact `0`** (`PG2`), projecting $Y$ onto a **lower-dimensional positroid boundary face** of the Amplituhedron.
4. **Phase IV (Crossing fake paths):** Creates an odd-permutation vertex-disjoint path tuple, flipping a Plücker minor to $-1 + O(\varepsilon) < 0$ (`PG4`) and ejecting $Y = C_H Z$ from $\mathcal{A}_{n,2,2}$ for every totally positive $Z$ (`PG6`, `PG7`).

**Non-planar corollary (strictly sharper than planarity):** Because the exact criterion is absence of odd-permutation *boundary* path tuples rather than graph planarity, a motif promotion can produce a **strictly non-planar quotient $H$** (e.g., containing a Kuratowski $K_{3,3}$ subgraph shielded on a single-source branch) that still stays $100\%$ inside $\mathrm{Gr}_{\ge 0}$ and $\mathcal{A}_{n,k,2}$ for all $w_G > 0$.

**Contrast with Amplituhedron spurious poles:** In BCFW triangulations of positive geometries, spurious internal boundaries ("fake poles") appear in oppositely-oriented pairs and **cancel identically** in the canonical-form sum (`PG5`). By contrast, crossing fake paths in a lossy motif promotion have **no canceling partner**—they inject an unmatched negative term into the LGV Plücker minor (`PG3`, `PG4`), violating total positivity.

### 6.2 Machine-Checked Lean 4 Theorems (`PositiveGeometryQuotient.lean`)

All 8 theorems verify in [`scripts/iterated_dynamics/PositiveGeometryQuotient.lean`](../scripts/iterated_dynamics/PositiveGeometryQuotient.lean) under Lean 4.33.0 with **zero `sorry`, zero custom axioms, and zero `Classical.choice`**:

| Theorem | Lean Identifier | Exact Statement |
|---|---|---|
| **PG1. Bisimulation Invariance** | `PG1_bisimulation_preserves_power`, `PG1_bisimulation_preserves_resolvent` *(0 axioms)* | $A_G P = P A_H \implies A_G^k P = P A_H^k$ and $G_R(G) P = P G_R(H)$, preserving $M_H = M_G$ identically. |
| **PG2. Phase III Pinch** | `PG2_pinch_collapses_plucker_zero` | Rank-1 bottleneck factorization $M(i,j) = u_i v_j$ forces $\det M = 0$ identically. |
| **PG3. Fake-Path Perturbation** | `PG3_fake_path_plucker_perturbation` | Exact expansion of $\det(M_G + D)$ isolating the negative crossing terms $-(b d_{21} + d_{12} c + d_{12} d_{21})$. |
| **PG4. Crossing Witness $< 0$** | `PG4_crossing_witness_negative_minor` | Any crossing witness with $0 \le m_{00}, m_{11} \le e < S \le m_{01}, m_{10}$ satisfies $\det M_H < 0$ strictly. |
| **PG5. Spurious Pole Cancellation** | `PG5_spurious_pole_cancels_exact` | Cleared-denominator triangulation identity $(x-b)(m-a) + (x-a)(b-m) = (x-m)(b-a)$ cancelling the internal pole $(x-m)$. |
| **PG6. Concrete $\mathcal{A}_{5,2,2}$ Ejection** | `PG6_crossing_ejects_amplituhedron_A522` *(0 axioms)* | Exact integer $4\times 4$ determinant check: the crossing witness yields $\langle Y, Z_0, Z_1 \rangle = -12 < 0$. |
| **PG7. Universal $\mathcal{A}_{5,2,2}$ Ejection** | `PG7_cauchy_binet_general_ejection` | By Cauchy–Binet, for **any** totally positive external brackets $B_{01}, B_{02}, B_{12} > 0$, a dominant negative minor $\det_{01} \le -S$ forces $\langle Y, Z_0, Z_1 \rangle < 0$. |

### 6.3 Exact-Rational Computational Verification (`positive_geometry_quotient_demo.py`)

Running [`scripts/iterated_dynamics/positive_geometry_quotient_demo.py`](../scripts/iterated_dynamics/positive_geometry_quotient_demo.py) verifies all results in exact `fractions.Fraction` arithmetic:
1. **Four-phase classification on 14-vertex $\mathrm{Gr}_+(2,5) \to \mathcal{A}_{5,2,2}$:** Phase I weighted bisimulation gives exact `0` difference in $M$; among the 17 acyclic internal merges, `2` are Phase II (interior), `4` are Phase III (exact `0` minor boundary pinch), and `11` are Phase IV (`11/11` hit $\det \approx -1$ and eject $Y$ from $\mathcal{A}_{5,2,2}$ with sign flips dropping $2 \to 1$).
2. **Stress test across 12 planar networks ($\mathrm{Gr}_+(2,5)$, $\mathrm{Gr}_+(2,6)$, $\mathrm{Gr}_+(3,6)$, single & multi-vertex simultaneous merges):** `261 / 261 (100.0%)` exact IFF theorem match, and `156 / 156 (100.0%)` constructive $\varepsilon$-witnesses hitting $\det \approx -1$.
3. **Non-planar $K_{3,3}$ corollary:** Explicit 25-vertex planar DAG whose quotient $H$ contains all `9/9` edges of $K_{3,3}$ (strictly non-planar by Kuratowski) yet has `0` odd LGV boundary tuples and stays in $\mathrm{Gr}_{\ge 0}(2,5)$ and $\mathcal{A}_{5,2,2}$ on `50/50` random positive weightings.
4. **Honest negative check on `RCD v0.2`:** Across the `261` promotions, the sign of $\Delta \mathrm{RCD}_{\text{v0.2}}$ correlates with crossing merges at `76.2%` (`70` non-crossing with $\Delta\mathrm{RCD}<0$, `35` with $\ge 0$; `27` crossing with $<0$, `129` with $\ge 0$)—confirming `RCD v0.2` is **not** an exact positivity separator.

### 6.4 Explicit Scope Boundary (No Overclaims)

- **Combinatorial & kinematic scope:** The theorems above prove an exact correspondence between acyclic DAG quotients and Postnikov total positivity / tree Amplituhedron membership. We do **not** claim to derive physical $\mathcal{N}=4$ SYM scattering amplitudes from DMST, nor that `RCD v0.2` alone detects positivity violations.

---

## 7. Honest Open Problems

1. **Approximate ($\varepsilon$-) bisimulation & rate–distortion trade-off:** Exact bisimulation eliminates phantom shortcuts completely (`0` error), whereas real agents and coarse-grained physical systems use lossy abstractions. Formalizing the quantitative trade-off between motif description length $\log_2 |M|$ and bounded phantom-shortcut rate / Wasserstein lifting error remains open.
2. **Coupling `RCD v0.2` to motif promotion:** Theorem 5 characterizes *when* a motif promotion preserves $D^1$/$D^2$ dynamics, and §6.3 shows $\Delta\mathrm{RCD}_{\text{v0.2}}$ alone is only a `76.2%` heuristic for non-crossing promotions. Characterizing which graph-theoretic objectives select near-bisimilar or positivity-preserving partitions remains open.
3. **Why complex $D^1$ amplitudes and the $L^2$ Born rule:** Section 5 proves that non-positive $D^1$ phases are *necessary* for Bell–CHSH violation (`Q4`) and that Plücker minors govern purity loss (`Q3`), but deriving *why* physical $D^1$ amplitudes carry complex $U(1)$ phases with quadratic probability weights—rather than postulating them—remains open.
4. **Full graph-level Lean 4 formalization of LGV:** Section 6 machine-checks the algebraic core (`PG1`–`PG7`) in pure Lean 4 core and verifies the full combinatorial LGV equivalence across `261` exact-rational networks; formalizing the full general-$k$ LGV sign-reversing involution directly inside Lean 4 remains a clean standalone goal.
5. **Continuum limit as iterated jet/path bundles:** Relating discrete $D^0, D^1, D^2$ towers to smooth path spaces $PM$, tangent/jet bundles $TM, TTM$, and diffeomorphism-invariant field theories remains a separate analytical problem.

---

## 8. Reproducibility

```bash
# Machine-check all 27 Lean 4 theorems (13 core + 6 quantum-D^1 + 8 positive-geometry; zero sorry, zero custom axioms)
lean scripts/iterated_dynamics/IteratedDynamicsSpace.lean
lean scripts/iterated_dynamics/D1QuantumPatterns.lean
lean scripts/iterated_dynamics/PositiveGeometryQuotient.lean

# Run finite verification suites (bisimulation, quantum-D^1, and Positive Geometry / Amplituhedron quotients)
python3 scripts/iterated_dynamics/iterated_dynamics_demo.py
python3 scripts/iterated_dynamics/d1_quantum_patterns_demo.py
python3 scripts/iterated_dynamics/positive_geometry_quotient_demo.py
```

---

## References

- Arkani-Hamed, N., & Trnka, J. (2014). The Amplituhedron. *Journal of High Energy Physics*, 2014(10), 030.
- Bell, J. S. (1964). On the Einstein Podolsky Rosen paradox. *Physics Physique Fizika*, 1(3), 195–200.
- Clauser, J. F., Horne, M. A., Shimony, A., & Holt, R. A. (1969). Proposed experiment to test local hidden-variable theories. *Physical Review Letters*, 23(15), 880–884.
- Gessel, I., & Viennot, G. (1985). Binomial determinants, paths, and hook length formulae. *Advances in Mathematics*, 58(3), 300–321.
- Lindström, B. (1973). On the vector representations of induced matroids. *Bulletin of the London Mathematical Society*, 5(1), 85–90.
- Park, D. (1981). Concurrency and automata on infinite sequences. In *Theoretical Computer Science*, Lecture Notes in Computer Science, Vol. 104, 167–183. Springer.
- Paige, R., & Tarjan, R. E. (1987). Three partition refinement algorithms. *SIAM Journal on Computing*, 16(6), 973–989.
- Postnikov, A. (2006). Total positivity, Grassmannians, and networks. arXiv:math/0609764.
