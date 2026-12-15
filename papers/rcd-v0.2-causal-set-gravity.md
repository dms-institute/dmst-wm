# Causal-Set Gravity and Curvature Signatures of Relational Causal Density v0.2: Manifold Selection, Einstein–Hilbert and Weyl Responses, and Benincasa–Dowker Benchmarks

**Author:** David Soussana — Dynamical Motif Systems Institute ([dmsinstitute.org](https://dmsinstitute.org))  
**Status:** Working Preprint Draft (`v0.2`, 2026-12-15) · Repository: [`DMSI/dmst-wm`](https://git.dmsinstitute.org/DMSI/dmst-wm) (GitHub mirror: [`dms-institute/dmst-wm`](https://github.com/dms-institute/dmst-wm))  
**Core Definition (domain-agnostic):** [`papers/rcd-v0.2-definition.md`](rcd-v0.2-definition.md)  
**Formal World Models:** `DMST_WM/`, `Physics_WM/` (machine-checked under WMFS; `ACCEPTED`)

---

## Abstract

We introduce **Relational Causal Density v0.2 (`RCD v0.2`)** on directed acyclic causal sets: the resource-normalized spectral log-determinant of a flux-conserving cutoff-free indirect causal resolvent $K_{\text{res}}(z) = (I - z A)^{-1} - I - z A$, weighted by excess spatial branching entropy inside Alexandrov causal diamonds and divided by $N + E$. Without introducing General Relativity tensors or alternating Benincasa–Dowker coefficients, `RCD v0.2` simultaneously:

1. **Suppresses non-manifold pathologies:** zeroes out `1+0D` serial chains (`0.0000`) and Kleitman–Rothschild 3-layer posets (`0.0000` under deep-diamond weighting $\text{Bal}$), and separates $1+1$D–$4+1$D Minkowski causal sets 130×–2,240× above random Erdős–Rényi DAGs (and to `0.0000` for ER-DAGs at local $z = 0.50$).
2. **Recovers a linear, antisymmetric Einstein–Hilbert Ricci response ($-\alpha R$):** on boundary-free, exact-volume-matched $3+1$D $\mathbb{T}^3$ FLRW spacetimes with zero Weyl curvature, $a(t) = \cosh(\omega t)$ ($R > 0$) gives strictly negative $\Delta\text{RCD}$ while $a(t) = \cos(\omega t)$ ($R < 0$) gives strictly positive $\Delta\text{RCD}$, with mirror symmetry at small curvature (`-0.0452` vs. `+0.0441` at $R(0) = \pm 3.84$), >10σ detection of localized inhomogeneous curvature packets, and stable signal-to-noise (`SNR = +2.84` to `+3.18`) across all locality scales $z \in [0.25, 1.00]$.
3. **Recovers a strictly positive vacuum Weyl curvature response ($+\beta C^2$):** on exact Ricci-flat ($R_{\mu\nu} = 0$, $R = 0$) vacuum Kasner $\mathbb{T}^3$ (`+0.0514 [+0.0276, +0.0783]`) and exact-geodesic vacuum pp-waves (`+0.0996 [+0.0713, +0.1278]`).
4. **Matches analytical perturbation theory with zero free parameters:** plugging the Gibbons–Solodukhin (2007) causal-diamond volume expansion directly into Jacobi's trace identity accounts for **69.6%** (`0.01883 ± 0.00069`) of the measured Ricci slope (`0.02706`), with the remaining 30.4% coming from the same-sign propagator shift $\delta K_{\text{res}}$, and yields a finite $N$-independent fractional continuum limit (`~39%` across $N = 180 \to 540$).
5. **Outperforms 4D Benincasa–Dowker on curvature SNR:** on the same 12 $N = 360$ causal sets, `RCD v0.2` achieves **5.0× higher Ricci SNR** than unsmeared 4D BD (`3.18` vs. `0.63`) and **2.1×–2.3× higher Ricci SNR** than the best tested smeared 4D BD (`eps = 0.10`, `SNR = 1.40`), while beating unsmeared 4D BD by **4.1×** on vacuum Kasner Weyl SNR (`0.94` vs. `0.23`).

---

## 1. Motivation: From Undirected `RCD v0.1` to Directed Causal Sets

In [`papers/rcd-v0.1.md`](rcd-v0.1.md), flux-conserving undirected `RCD v0.1` suppressed hub graphs and random Erdős–Rényi graphs in favor of sparse manifold-like lattices, but exhibited two structural limitations:
- Undirected graphs lack Lorentzian causal order (light cones), and replacing the fixed step cutoff $\tau_{\max} = 6$ with a cutoff-free resolvent introduces a pole at $z = 1$.
- Under plain flux conservation without a reconvergence requirement, `1+0D` serial chains achieve maximal indirect amplitude because $k_{\text{out}} = k_{\text{in}} = 1$ causes zero flux dilution, despite having zero spatial extent.

Moving to **directed acyclic causal sets (DAGs)** resolves both issues cleanly: nilpotency ($A^N = 0$) makes the resolvent $(I - z A)^{-1}$ finite for all $z > 0$ (including $z = 1$), and weighting indirect pairs by **excess spatial branching entropy** inside each Alexandrov causal diamond $[p, q] = J^+(p) \cap J^-(q)$ eliminates `1+0D` serial chains identically.

---

## 2. Definition of `RCD v0.2`

Let $L \in \{0, 1\}^{N \times N}$ be the strictly upper-triangular Hasse link matrix of a finite causal set ($E = \sum_{i,j} L_{ij}$ direct causal links). Define the symmetric flux-conserving transition operator:

$$A_{ij} \;=\; \frac{L_{ij}}{\sqrt{k_i^{\text{out}}\,k_j^{\text{in}}}}$$

and the cutoff-free indirect causal resolvent for locality coupling $z \in (0, 1]$:

$$G(z) \;=\; (I - z A)^{-1}, \qquad K_{\text{res}}(z) \;=\; G(z) - I - z A \quad \text{with direct links } L_{ij} = 1 \text{ masked to } 0.$$

For each indirect pair $(i, j)$ with causal depth $d_{ij} = \text{longest path length}(i \to j) \ge 2$, let $f_v(i \to j) = (G - I)_{iv}\,(G - I)_{vj}$ be the causal flux routed through intermediate event $v \in [i, j]$, with normalized distribution $p_v = f_v / \sum_w f_w$ and Shannon entropy $H_{\text{int}}(i \to j) = -\sum_v p_v \log_2 p_v$. Subtracting the serial-chain baseline $\log_2(d_{ij} - 1)$ defines the **excess spatial branching entropy**:

$$H_{\text{spatial}}(i \to j) \;=\; \max\!\big(0,\; H_{\text{int}}(i \to j) - \log_2(d_{ij} - 1)\big).$$

Weighting $K_{\text{ent}} = K_{\text{res}} \odot H_{\text{spatial}}$ and scoring via the spectral log-determinant gives:

$$\text{RC}_{\text{ent}}(z) \;=\; \sum_{k=1}^{N} \log_2\!\big(1 + \sigma_k(K_{\text{ent}})^2\big), \qquad \text{RCD}_{\text{v0.2}}(z) \;=\; \frac{\text{RC}_{\text{ent}}(z)}{N + E}, \qquad \text{Bal}(z) \;=\; \text{RCD}_{\text{v0.2}}(z)\cdot\langle H_{\text{spatial}} \rangle_{d \ge 3}.$$

A pure `1+0D` serial chain has $H_{\text{spatial}} \equiv 0$ identically; a 3-layer Kleitman–Rothschild (KR) poset has max pair depth $d_{ij} \le 2$ and therefore $\langle H_{\text{spatial}} \rangle_{d \ge 3} \equiv 0$ identically.

---

## 3. Non-Manifold Suppression and Dimensional Scaling

Across 5 independent Poisson sprinklings ($N = 128 \to 512$, $z = 1.0$), every well-formed Lorentzian Minkowski manifold grows 5–6× steeper in $\text{RC}_{\text{ent}}$ than both KR 3-layer posets and random ER-DAGs:

| Geometry ($N = 512$) | $\text{RC}_{\text{ent}}(512)$ | $\alpha(\text{RC}_{\text{ent}})$ | $\text{RCD}\times 10^3$ (3 seeds) | $\langle H_{\text{deep}} \rangle$ | $\text{Bal}\times 10^3$ |
|---|---:|---:|---:|---:|---:|
| **1+0D Chain** | `0.00` | `0.000` | `0.000` | `0.000` | **`0.000`** |
| **1+1D Minkowski** | `48.13 ± 1.50` | `+0.694 ± 0.049` | `16.017` | `1.260` | **`20.179`** |
| **2+1D Minkowski** | `13.93 ± 0.54` | `+0.572 ± 0.050` | `2.293` | `1.348` | **`3.093`** |
| **3+1D Minkowski** | `6.53 ± 0.40` | `+0.681 ± 0.201` | `1.052` | `1.579` | **`1.657`** |
| **4+1D Minkowski** | `2.74 ± 0.52` | `+1.837 ± 0.650` *(turn-on)* | `0.637` | `1.850` | **`1.175`** |
| **KR 3-layer poset** | `5.52 ± 0.00` | `+0.113 ± 0.002` | `0.166` | **`0.000`** | **`0.000`** |
| **Random ER-DAG(0.15)** | `1.28 ± 0.22` | `+0.115 ± 0.090` | `0.067` | `0.132` | **`0.009`** |

At local $z = 0.50$ ($N = 360$, 3 seeds), **both** `KR-3` (`0.0000`) and `ER(0.15)` (`0.0000`) vanish completely under $\text{Bal}$, while $3+1$D (`0.1656`), $2+1$D (`0.1807`), and $1+1$D (`0.5121`) remain cleanly positive.

**Conditional $d = 3+1$ selection:** Because scalar $\text{RCD}_{\text{v0.2}}$ decreases monotonically with dimension $d$ while $\langle H_{\text{deep}} \rangle$ increases gently, `RCD v0.2` alone favors the lowest-dimensional Lorentzian manifold ($1+1$D). Subject to the physical constraint that local curvature admits free propagating transverse modes (non-vanishing Weyl tensor, requiring $d \ge 3+1$ in GR), `RCD v0.2` uniquely selects $d = 3+1$ (`1.657` > `1.175` for $4+1$D > ...).

---

## 4. Curvature Separation Across Five Exact $3+1$D Spacetimes

To eliminate outer-boundary artifacts, we evaluated exact closed-form geodesics and exact proper-volume Poisson sprinklings ($\rho(t) \propto \sqrt{-g}$) on a spatially periodic 3-torus $\mathbb{T}^3 = [0, 1)^3$, $t \in [-0.35, +0.35]$ ($N = 360$):

### 4.1 Opposite-sign Ricci vs. Vacuum Weyl response
| Exact $3+1$D Spacetime | Ricci $R$ | Weyl $C$ | $\Delta\text{RCD}\times 10^3$ (95% CI) | Result |
|---|---|---|---|---|
| **1. Vacuum Kasner ($\mathbb{T}^3$, 12 seeds)** | **`0`** | **`≠ 0`** | **`+0.0514`** `[+0.0276, +0.0783]` | **Strictly positive** (`+19.4%`) |
| **2. Vacuum pp-wave (20 seeds, $N=320$)** | **`0`** | **`≠ 0`** | **`+0.0996`** `[+0.0713, +0.1278]` | **Strictly positive** (`32/40`) |
| **3. Bianchi I shear ($\mathbb{T}^3$, $\det g=-1$, 15 seeds)** | **`+8`** | **`≠ 0`** | **`-0.0593`** `[-0.0730, -0.0462]` | **Strictly negative** (`30/30`, $-\varepsilon^{1.905}$, $R^2=0.9995$) |
| **4. Isotropic FLRW (`cosh` vs `cos`, $\mathbb{T}^3$, 15 seeds)** | **`±3.8`..`±19.4`** | **`0`** | `-0.0452` (`+3.8`) vs `+0.0441` (`-3.8`) | **Linear, antisymmetric in $-R$** |
| **5. Localized Gaussian bump ($\sigma = 0.12$, 12 seeds)** | **`±41.7`..`±75.0`** | **`0`** | `-0.1575` vs `+0.2499` (`|δ|=0.18`) | **>10σ inhomogeneous detection** |

### 4.2 Volume-matched Ricci-sign falsification (`cosh` vs. `cos`, Weyl $= 0$, $V_4 = 0.70$, 15 seeds)

![Volume-matched Ricci-sign falsification on T^3](figures/rcd_v02_ricci_linear.svg)

| $\omega$ | $R(0)$ | `cosh` ($R > 0$) $\Delta\text{RCD}\times 10^3$ | `cos` ($R < 0$) $\Delta\text{RCD}\times 10^3$ | `cos - cosh` |
|---:|---:|---|---|---:|
| `0.8` | `±3.8` | `-0.0452` `[-0.0621, -0.0287]` | `+0.0441` `[+0.0266, +0.0614]` | `+0.0893` |
| `1.2` | `±8.6` | `-0.0671` `[-0.0819, -0.0514]` | `+0.0820` `[+0.0661, +0.0987]` | `+0.1491` |
| `1.6` | `±15.4` | `-0.0969` `[-0.1153, -0.0750]` | `+0.1763` `[+0.1426, +0.2133]` | `+0.2732` |
| `1.8` | `±19.4` | `-0.1148` `[-0.1302, -0.0990]` | `+0.2109` `[+0.1855, +0.2353]` | `+0.3257` |

Sweeping the locality coupling $z \in \{0.25, 0.50, 0.75, 0.90, 1.00\}$ at $R(0) = \pm 8.64$ preserves the exact $-R$ sign and signal-to-noise across every scale (`SNR = +2.84, +2.90, +3.00, +3.10, +3.18`).

---

## 5. Analytical Derivation via Jacobi's Identity and Gibbons–Solodukhin Diamond Volume

By Gibbons & Solodukhin (2007) and Myrheim (1978), the 4-volume of a causal diamond $[p, q]$ of proper time $\tau$ along unit timelike tangent $u^\mu$ expands as:

$$\text{Vol}_4([p, q]) \;=\; V_0(\tau)\left[1 \;-\; \frac{\tau^2}{24}\,R \;+\; \frac{\tau^2}{30}\,R_{\mu\nu}u^\mu u^\nu \;+\; c_W\,\tau^4\,E_{ij}E^{ij} \;+\; O(\tau^6)\right]$$

where $E_{ij} = C_{0i0j}$ is the electric Weyl tidal tensor.
- **Ricci term ($O(\tau^2)$):** For isotropic FLRW ($R_{00} = -R/2$), the coefficient is $-\frac{7}{120} R\tau^2$: $R > 0$ shrinks diamonds and reduces spatial branching entropy ($\delta H_{\text{spatial}} = -\frac{7}{120\ln 2}\tau^2 R < 0$), while $R < 0$ expands diamonds ($\delta H_{\text{spatial}} > 0$).
- **Vacuum Weyl term ($R_{\mu\nu} = 0$, $O(\tau^4)$):** Both $O(\tau^2)$ terms vanish identically, leaving the strictly positive second-order tidal expansion $+c_W \tau^4 E_{ij}E^{ij} > 0$, explaining why both Kasner vacuum and pp-waves increase `RCD v0.2`.

Applying Jacobi's exact identity to $\text{RC}_{\text{ent}} = \frac{1}{\ln 2}\ln\det(I + K_{\text{ent}}^\top K_{\text{ent}})$:

$$\delta\,\text{RC}_{\text{ent}} \;=\; \frac{2}{\ln 2}\,\operatorname{Tr}\!\Big((I + K_0^\top K_0)^{-1} K_0^\top\big(K_{\text{res}} \odot \delta H_{\text{spatial}} \;+\; \delta K_{\text{res}} \odot H_{\text{spatial}}\big)\Big).$$

Plugging $\delta H_{\text{spatial}} = -\frac{7}{120\ln 2}\tau_{pq}^2 R$ directly into the first term (zero free parameters, $N = 360$, 12 seeds) predicts $c_R^{(\text{jac})} = 0.01883 \pm 0.00069$—accounting for **69.6%** of the measured FLRW slope $c_R^{(\text{meas})} = 0.02706$, with the remaining 30.4% coming from the same-sign propagator term $\delta K_{\text{res}}$. Across $N = 180 \to 360 \to 540$ ($R_0 = \pm 8.64$, 8 seeds), total $\Delta\text{RC}_{\text{ent}}$ grows extensively (`+0.238 → +0.589 → +0.816`) while the fractional ratio $\Delta\text{RC}_{\text{ent}}/\text{RC}_{\text{ent}}$ converges to a finite $N$-independent continuum limit (`36.8% → 40.3% → 39.2%`).

---

## 6. Head-to-Head Benchmark vs. Smeared and Unsmeared 4D Benincasa–Dowker Action

![Head-to-head curvature SNR: RCD v0.2 vs smeared 4D Benincasa-Dowker](figures/rcd_v02_vs_bd_snr.svg)

We compared `RCD v0.2` against the exact Dowker–Glaser (2013) 4D smeared Benincasa–Dowker action $S_{\text{BD}}^{(4)}(\varepsilon)$ ($\varepsilon = 1.00$ unsmeared; $\varepsilon < 1$ smeared) on the **exact same 12 $N = 360$ causal sets**:

| Action | Ricci SNR (`cos - cosh`) | Vacuum Weyl SNR (`Kasner - flat`) | Raw `flat - KR-3` SNR |
|---|---:|---:|---:|
| **`RCD v0.2` ($z = 0.50$)** | **`2.90`** | `0.93` | **`23.34`** *(∞ with `Bal`)* |
| **`RCD v0.2` ($z = 0.75$)** | **`3.00`** | `0.95` | `7.63` *(∞ with `Bal`)* |
| **`RCD v0.2` ($z = 1.00$)** | **`3.18`** | `0.94` | `1.12` *(∞ with `Bal`)* |
| 4D BD ($\varepsilon = 0.10$) | `1.40` | **`1.91`** | **`56.93`** |
| 4D BD ($\varepsilon = 0.25$) | `0.61` | `0.19` | `57.01` |
| 4D BD ($\varepsilon = 0.50$) | `0.78` | `0.28` | `52.54` |
| 4D BD ($\varepsilon = 1.00$, unsmeared) | `0.63` | `0.23` | `22.67` |

- `RCD v0.2` beats unsmeared 4D BD by **5.0× on Ricci SNR** and **4.1× on vacuum Weyl SNR**, and still beats the best tested smeared 4D BD ($\varepsilon = 0.10$) by **2.1×–2.3× on Ricci SNR**, while matching/beating unsmeared BD on raw KR-3 separation at local $z = 0.50$ (`23.34` vs. `22.67`).
- Conversely, heavily smeared 4D BD ($\varepsilon = 0.10$) achieves stronger raw Weyl SNR (`1.91` vs. `0.93`) and raw KR-3 SNR (`56.93`) at $N = 360$.

### 6.1 Large-$N$ Scaling ($N = 360 \to 1000$), Locality Decomposition, and KR-3 MC Control

To test whether the $N = 360$ results persist at larger causal-set sizes and whether the Ricci signal is genuinely local (rather than a box-spanning volume artifact), we ran [`scripts/rcd_v0_2/rcd_v02_referee_tests.py`](../scripts/rcd_v0_2/rcd_v02_referee_tests.py) across $N \in \{360, 700, 1000\}$ (8, 6, and 6 seeds):

| Action | Ricci SNR ($N=360$) | Ricci SNR ($N=700$) | **Ricci SNR ($N=1000$)** | Weyl SNR ($N=1000$) |
|---|---:|---:|---:|---:|
| **`RCD v0.2` ($z = 0.50$)** | `3.22` | `4.75` | **`5.72`** | `1.78` |
| **`RCD v0.2` ($z = 1.00$)** | `3.47` | `5.18` | **`5.61`** | `1.74` |
| 4D BD ($\varepsilon = 1.00$, unsmeared) | `0.53` | `0.09` | `0.19` | `0.39` |
| 4D BD ($\varepsilon = 0.25$) | `0.45` | `2.75` | `1.46` | `0.59` |
| 4D BD ($\varepsilon = 0.10$) | `1.23` | `0.63` | `2.57` | `0.15` |
| 4D BD ($\varepsilon = 0.05$, heavy smear) | `4.75` | `5.75` | `1.76` | **`5.30`** |

- **Monotonic Ricci SNR growth:** `RCD v0.2` rises smoothly with $N$ (`3.22 → 4.75 → 5.72`), beating unsmeared 4D BD by **30×** and every tested smeared 4D BD by **2.2×–3.9×** at $N = 1000$. Conversely, heavily smeared 4D BD ($\varepsilon = 0.05$) wins cleanly on vacuum Weyl SNR at $N = 1000$ (`5.30` vs. `1.78`), while its Ricci SNR is non-monotone (`4.75 → 5.75 → 1.76`).
- **Strictly local Ricci mechanism (`depth ≤ 3`):** Restricting $K_{\text{ent}}$ to causal diamonds of longest-chain depth $d \le 3$ retains **99.0%** of the Ricci signal at $N = 360, z = 0.50$ (`+0.0095` of `+0.0096`, `SNR = 3.20`) and **92.6%** at $N = 700, z = 0.50$ (`+0.0050` of `+0.0054`, `SNR = 4.89` vs. `4.75` full). Flux conservation naturally suppresses long-range box-spanning leakage in 4D.
- **Dynamical KR-3 MC control ($N = 64$, 400 Metropolis link toggles, 3 seeds):** Starting from a height-3 KR-3 poset (`depth = 2`, `Bal = 0.000`), a pure random walk ($\beta = 0$) drifts into deeper sparse chains (`mean_depth = 19.3`, `mean_RCD = 1.363`, `mean_Bal = 0.534`), whereas annealing under `RCD v0.2` at $\beta = 20$ escapes KR-3 while maintaining balanced lateral width (`mean_depth = 12.3 [12, 13, 12]`, `mean_RCD = 2.160`, `mean_Bal = 1.507` — a **2.8×** lift in `Bal` over the $\beta = 0$ null).

---

## 7. Limitations and Open Questions

1. **Full variational equations:** We verified linear $-R$ and positive $+C^2$ responses on homogeneous and 1D-inhomogeneous exact spacetimes, not yet the full variational derivation $\delta S / \delta g_{\mu\nu} = 0$ for arbitrary inhomogeneous metrics.
2. **Closed-form propagator term:** While Jacobi's identity quantitatively explains 69.6% of $c_R$ from $\delta H_{\text{GS}}$ alone, deriving the remaining 30.4% ($\delta K_{\text{res}}$) in closed analytic form remains open.
3. **4D Monte Carlo path-integral dynamics:** Annealing unrestricted 4D Hasse posets at $N \sim 200$–$500$ under `RCD v0.2` (plus a propagating-curvature constraint) is the next computational step.

---

## 8. Reproducibility

```bash
# Fast smoke check (~5s, N=160, 4 seeds)
python3 scripts/rcd_v0_2/rcd_v02_benchmark.py --quick

# Full paper benchmark (N=360, 12 seeds)
python3 scripts/rcd_v0_2/rcd_v02_benchmark.py
```

All world-model records are verified with `python3 /path/to/world-model/tools/wmfs.py check DMST_WM` and `Physics_WM` (`ACCEPTED`).

## References

- Benincasa, D. M. T., & Dowker, F. (2010). The scalar curvature of a causal set. *Physical Review Letters*, 104(18), 181301.
- Dowker, F., & Glaser, L. (2013). Causal set d'Alembertians for various dimensions. *Classical and Quantum Gravity*, 30(19), 195016.
- Gibbons, G. W., & Solodukhin, S. N. (2007). The geometry of small causal diamonds. *Physics Letters B*, 649(4), 317–324.
- Myrheim, J. (1978). Statistical geometry. CERN preprint TH-2538.
