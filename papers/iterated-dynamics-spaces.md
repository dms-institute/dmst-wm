# Iterated Dynamics Spaces ($D^0, D^1, D^2, \dots, D^n$): Formal Definitions, Rewrite Metrics, Motif Promotion, and Bisimulation Theorems

**Author:** David Soussana — Dynamical Motif Systems Institute ([dmsinstitute.org](https://dmsinstitute.org))  
**Status:** Core DMST Formalization (2026-12-15) · Repository: [`DMSI/dmst-wm`](https://git.dmsinstitute.org/DMSI/dmst-wm) (GitHub mirror: [`dms-institute/dmst-wm`](https://github.com/dms-institute/dmst-wm))  
**Lean 4 Verification:** [`scripts/iterated_dynamics/IteratedDynamicsSpace.lean`](../scripts/iterated_dynamics/IteratedDynamicsSpace.lean) (13 theorems, pure Lean 4 core, zero `sorry`, zero custom axioms)  
**Executable Reference:** [`scripts/iterated_dynamics/iterated_dynamics_demo.py`](../scripts/iterated_dynamics/iterated_dynamics_demo.py)  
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
- **Bisimilar (Dynamics-Preserving) Promotion:** A motif promotion $\pi$ additionally satisfies **forward path lifting (bisimulation)** if every abstract transition from $\pi(u)$ is realizable from $u$:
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
   - Partition refinement computes the exact **coarsest bisimilar promotion** (`8` motifs, **`3.00 bits`**), achieving **`0` phantom shortcuts** (`exact_fiber = 30/30`). The exact minimum information cost to eliminate phantom planning in this system is `+0.415 bits` above the lossy quotient.
3. **3-Level Composed Tower ($D^0 \to M_1 \to M_2$):**
   - Composing the coarsest bisimulation $\pi_1 : D^0 \to M_1$ (`8` motifs) with a second terminal-goal bisimulation $\pi_2 : M_1 \to M_2$ (`6` motifs) yields a bisimilar map $\pi_2 \circ \pi_1 : D^0 \to M_2$ with `0` phantom shortcuts (`exact_fiber = 26/26`) and exact contraction $d_2 \le d_1 \le d_0$ on all 30 reachable pairs.

---

## 5. Honest Open Problems

1. **Approximate ($\varepsilon$-) bisimulation & rate–distortion trade-off:** Exact bisimulation eliminates phantom shortcuts completely (`0` error), whereas real agents and coarse-grained physical systems use lossy abstractions. Formalizing the quantitative trade-off between motif description length $\log_2 |M|$ and bounded phantom-shortcut rate / Wasserstein lifting error remains open.
2. **Coupling `RCD v0.2` to motif promotion:** Theorem 5 characterizes *when* a motif promotion preserves $D^1$/$D^2$ dynamics; it does *not* prove that maximizing `RCD v0.2` automatically selects bisimilar partitions. Testing when RCD-optimal partitions approximate coarsest bisimulations is an open empirical and mathematical question.
3. **Continuum limit as iterated jet/path bundles:** Relating discrete $D^0, D^1, D^2$ towers to smooth path spaces $PM$, tangent/jet bundles $TM, TTM$, and diffeomorphism-invariant field theories remains a separate analytical problem.

---

## 6. Reproducibility

```bash
# Machine-check all 13 theorems in Lean 4 (zero sorry, zero custom axioms)
lean scripts/iterated_dynamics/IteratedDynamicsSpace.lean

# Run concrete finite verification & bisimulation information-gap demo
python3 scripts/iterated_dynamics/iterated_dynamics_demo.py
```
