# Relational Causal Density v0.2 (`RCD v0.2`): Formal Definition

**Author:** David Soussana — Dynamical Motif Systems Institute ([dmsinstitute.org](https://dmsinstitute.org))  
**Status:** Core DMST Definition (`v0.2`, 2026-12-15) · Repository: [`DMSI/dmst-wm`](https://git.dmsinstitute.org/DMSI/dmst-wm) (GitHub mirror: [`dms-institute/dmst-wm`](https://github.com/dms-institute/dmst-wm))  
**Formal World Model Records:** [`DMST_WM/definitions/rcd_v02.jsonl`](../DMST_WM/definitions/rcd_v02.jsonl) (general), [`Physics_WM/definitions/rcd_v02.jsonl`](../Physics_WM/definitions/rcd_v02.jsonl) (directed causal-set specialization)  
**Domain Applications (kept separate):**
- Causal-set gravity & curvature benchmarks: [`papers/rcd-v0.2-causal-set-gravity.md`](rcd-v0.2-causal-set-gravity.md)
- Exploratory finite-$N$ QFT/matter note: [`papers/hasse-resolvent-qg-matter.md`](hasse-resolvent-qg-matter.md)

---

## 1. Purpose

This document defines **Relational Causal Density v0.2 (`RCD v0.2`)** as a **domain-agnostic structural observable** on directed acyclic causal graphs (posets / Hasse diagrams; cf. the causal-set programme, Bombelli et al. 1987), independent of any physical theory or spacetime interpretation.

`RCD v0.2` measures how many independent, *spatially reconvergent* indirect causal channels a directed acyclic graph supports per unit of graph size ($N + E$). It replaces the undirected fixed-cutoff `RCD v0.1` ([`papers/rcd-v0.1.md`](rcd-v0.1.md)) with a cutoff-free directed resolvent weighted by excess interval branching entropy.

---

## 2. Mathematical Definition

Let $G = (V, E)$ be a finite directed acyclic graph (DAG) with $|V| = N$ vertices in topological order, strictly upper-triangular Hasse link matrix $L \in \{0, 1\}^{N \times N}$, and total link count $E = \sum_{i,j} L_{ij}$.

### 2.1 Flux-Conserving Transition Operator
Let $k_i^{\text{out}} = \sum_j L_{ij}$ and $k_j^{\text{in}} = \sum_i L_{ij}$. Define the symmetric flux-conserving transition operator (the directed analogue of the standard normalized adjacency $D^{-1/2} A D^{-1/2}$; Chung 1997):

$$A_{ij} \;=\; \begin{cases} \dfrac{L_{ij}}{\sqrt{k_i^{\text{out}}\,k_j^{\text{in}}}} & \text{if } k_i^{\text{out}} > 0 \text{ and } k_j^{\text{in}} > 0, \\ 0 & \text{otherwise.} \end{cases}$$

### 2.2 Cutoff-Free Indirect Resolvent
For locality coupling $z \in (0, 1]$, nilpotency ($A^N = 0$) guarantees that the full resolvent exists without a path-length cutoff (the attenuated walk sum $(I - zA)^{-1}$ is the same resolvent used in Katz 1953 centrality):

$$G(z) \;=\; (I - z A)^{-1} \;=\; \sum_{m=0}^{N-1} z^m A^m.$$

Define the strict indirect causal kernel $K_{\text{res}}(z)$ by removing self-loops and direct links:

$$K_{\text{res}}(z) \;=\; G(z) - I - z A, \qquad \big[K_{\text{res}}(z)\big]_{ij} \leftarrow 0 \text{ whenever } L_{ij} = 1 \text{ or } i = j.$$

### 2.3 Excess Interval Branching Entropy
For each ordered pair $(i, j)$ with $L_{ij} = 0$ and longest directed path length $d(i, j) \ge 2$, let $G_{\text{strict}} = G(z) - I$. For every intermediate vertex $v$ strictly between $i$ and $j$, define the normalized path-flux distribution inside the interval $[i, j]$ and its Shannon (1948) entropy:

$$p_{ij}(v) \;=\; \frac{(G_{\text{strict}})_{iv}\,(G_{\text{strict}})_{vj}}{\sum_u (G_{\text{strict}})_{iu}\,(G_{\text{strict}})_{uj}}, \qquad H_{\text{int}}(i, j) \;=\; -\sum_v p_{ij}(v)\log_2 p_{ij}(v).$$

A pure 1D serial chain of length $d(i, j)$ has $d(i, j) - 1$ intermediate vertices with maximal uniform entropy $\log_2(d(i, j) - 1)$ despite having zero lateral branching. Subtracting this 1D baseline defines the **excess lateral (spatial) branching entropy**:

$$H_{\text{spatial}}(i, j) \;=\; \max\!\big(0,\; H_{\text{int}}(i, j) - \log_2(d(i, j) - 1)\big).$$

Weight the indirect kernel entrywise:

$$\big[K_{\text{ent}}(z)\big]_{ij} \;=\; \big[K_{\text{res}}(z)\big]_{ij} \cdot H_{\text{spatial}}(i, j).$$

### 2.4 Spectral Channel Count and Resource Normalization
Let $\{\sigma_k\}$ be the singular values of $K_{\text{ent}}(z)$ (equivalently $\sigma_k^2 = \lambda_k(K_{\text{ent}}^\top K_{\text{ent}})$). Define (a log-det form analogous to Gaussian MIMO channel capacity; Telatar 1999):

$$\text{RC}_{\text{ent}}(L; z) \;=\; \sum_{k=1}^{N} \log_2\!\big(1 + \sigma_k^2\big) \;=\; \frac{1}{\ln 2}\,\ln\det\!\big(I + K_{\text{ent}}^\top K_{\text{ent}}\big),$$

$$\text{RCD}_{0.2}(L; z) \;=\; \frac{\text{RC}_{\text{ent}}(L; z)}{N + E}.$$

### 2.5 Deep-Interval Balance Observable (`Bal`)
To filter shallow 3-layer posets whose longest chains satisfy $d(i, j) \le 2$ identically, define the mean excess branching entropy over deep intervals ($d(i, j) \ge 3$):

$$\langle H_{\text{deep}} \rangle \;=\; \operatorname{mean}_{\,d(i,j)\ge 3} H_{\text{spatial}}(i, j) \quad (\text{or } 0 \text{ if no pair has } d(i,j)\ge 3),$$

$$\text{Bal}(L; z) \;=\; \text{RCD}_{0.2}(L; z) \cdot \langle H_{\text{deep}} \rangle.$$

---

## 3. Structural (Domain-Independent) Properties

1. **Exact finiteness at $z = 1$:** Because $L$ is strictly upper-triangular, $A^N = 0$, so $(I - z A)^{-1}$ has no pole for any finite $z > 0$.
2. **Exact vanishing on 1D serial chains:** Every interval in a 1D chain has $H_{\text{int}}(i, j) \le \log_2(d(i, j) - 1)$, giving $H_{\text{spatial}} \equiv 0 \implies \text{RCD}_{0.2} \equiv 0$.
3. **Exact vanishing of `Bal` on $h \le 3$ posets (including Kleitman–Rothschild 3-layer orders; Kleitman & Rothschild 1975):** Any poset of height $\le 3$ has maximum path length $d \le 2$, so the set $\{d(i, j) \ge 3\}$ is empty and $\text{Bal} \equiv 0$ identically.
4. **Flux conservation & resource normalization:** Degree normalization $D_{\text{out}}^{-1/2} L D_{\text{in}}^{-1/2}$ penalizes hub/star bottlenecks, while division by $N + E$ penalizes dense random-graph edge inflation.

---

## 4. Reference Implementation

The canonical reference implementation is `eval_rcd_v02(L, z)` in [`scripts/rcd_v0_2/rcd_v02_benchmark.py`](../scripts/rcd_v0_2/rcd_v02_benchmark.py).

---

## References

- Bombelli, L., Lee, J., Meyer, D., & Sorkin, R. D. (1987). Space-time as a causal set. *Physical Review Letters*, 59(5), 521–524.
- Chung, F. R. K. (1997). *Spectral Graph Theory*. CBMS Regional Conference Series in Mathematics, Vol. 92. American Mathematical Society.
- Katz, L. (1953). A new status index derived from sociometric analysis. *Psychometrika*, 18(1), 39–43.
- Kleitman, D. J., & Rothschild, B. L. (1975). Asymptotic enumeration of partial orders on a finite set. *Transactions of the American Mathematical Society*, 205, 205–220.
- Shannon, C. E. (1948). A mathematical theory of communication. *Bell System Technical Journal*, 27(3), 379–423.
- Telatar, E. (1999). Capacity of multi-antenna Gaussian channels. *European Transactions on Telecommunications*, 10(6), 585–595.
- DMST internal: `RCD v0.1` ([`papers/rcd-v0.1.md`](rcd-v0.1.md)); causal-set gravity benchmarks ([`papers/rcd-v0.2-causal-set-gravity.md`](rcd-v0.2-causal-set-gravity.md)).
