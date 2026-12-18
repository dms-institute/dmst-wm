# DMST synergy tests on toy stochastic networks

Code: `synergy_tests.py` (numpy + matplotlib). Raw and summary numbers: `results.json`. Plots: `test1.png`, `test2.png`, `test3.png`.
To reproduce: `python synergy_tests.py` (about 5 min).

## Methods

**Dynamics.** Synchronous kinetic-Ising / noisy-threshold units: P(x_i(t+1)=1 | x(t)) = sigmoid(beta * (sum_j W_ij s_j(t) + h_i)), with s = 2x-1, beta = 1 and h = 0. For N <= 12 the full 2^N x 2^N transition matrix is built, the stationary distribution pi is found by power iteration, and every information quantity is computed **exactly** from p(x_t, x_{t+1}) = pi(x_t) T(x_t, x_{t+1}). There is no estimator bias. Only Lempel-Ziv uses simulated trajectories (4000 steps).

**Measures (bits).**
- phi_cut(A|B) = I(X_t;X_{t+1}) - I(A_t;A_{t+1}) - I(B_t;B_{t+1}). This is the whole-minus-sum time-delayed MI across a given cut (phi_WMS, Mediano et al. 2019, for a fixed partition; it can be negative).
- phi_MIB: phi_cut at the bipartition that minimises phi_cut / min(H(A),H(B)). This is the IIT-2.0-style minimum-information bipartition (Balduzzi & Tononi 2008). All bipartitions are searched.
- O-information (Rosas et al. 2019) on the stationary distribution: O = (n-2)H(S) + sum_j [H(S_j) - H(S without j)]. O < 0 means synergy-dominated.
- Reconvergence: the number of ordered node pairs (i,j) connected by >= 2 distinct simple directed paths of length <= 4.
- LZ: Lempel-Ziv (LZ76, Kaspar-Schuster) complexity, normalised by n/log2 n. Reported per channel and as a mean, and also for the concatenated spatiotemporal string.
- Statistics: paired differences over seeds. Reported as mean +- sd, a paired t statistic, and a one-sided sign-flip permutation p-value (20,000 flips). scipy was not available.

## Test 1: cerebellum-like vs cortex-like region (N=12, 10 seeds)

Both networks share the same 6-node recurrent "cortex" block (rest). They also have the same 4 cross-cut edges: 2 single input channels and 2 single output channels. Only the internal architecture of the 6-node region R changes:
- **Cerebellum-like:** two segregated 3-node feedforward modules (a->b, a->c, b->c).
- **Cortex-like:** a recurrent block with random dense cross-links (p = 0.6, 20% inhibitory).

| | cerebellum-like R | cortex-like R |
|---|---|---|
| internal reconvergence (pairs) | 2.0 +- 0.0 | 28.2 +- 2.1 |
| internal edges | 6 | 19.5 +- 2.7 |
| phi_cut(R \| rest) | **0.358 +- 0.087** | **0.263 +- 0.039** |
| phi_cut / I(X;X') | 0.152 +- 0.040 | 0.090 +- 0.013 |
| O-info within R | 0.0002 | 0.025 +- 0.033 |

Paired cortex-minus-cerebellum phi_cut = -0.095 (t = -3.79). The one-sided p for cortex > cerebellum is 0.999.

**Verdict: FAIL, and the setup itself failed.**
1. With pair-count reconvergence at this size, segregated feedforward modules **cannot** have higher internal reconvergence than a recurrent block. Cycles create many more path pairs, so the premise "high internal reconvergence but low synergy" was not realised. Here synergy and reconvergence did come apart, but in the opposite direction to the intended contrast.
2. Synergy across the cut was *higher* for the cerebellum-like region. A likely reason: strong single channels feeding near-deterministic chains carry large time-delayed MI that only the whole network captures. phi_WMS is known to be inflated by this kind of redundancy and transmission, since it is not a pure synergy measure (Mediano et al.). A phi_R (redundancy-corrected) or PhiID synergy measure would be the next thing to try.

## Test 2: feedforward vs recurrent, matched (N=8, 30 pairs)

Each pair has the same N (8), edge count (18), identical weight multiset (the recurrent graph gets the feedforward graph's weights, permuted), and an identical reconvergence count (17.2 +- 1.9 in both conditions, matched exactly per pair). The recurrent graphs are required to contain a directed cycle.

| | feedforward (DAG) | recurrent |
|---|---|---|
| phi_MIB | 0.553 +- 0.116 | 0.500 +- 0.149 |
| O-information | 0.029 +- 0.025 | 0.030 +- 0.031 |
| I(X_t;X_t+1) | 1.677 +- 0.134 | 1.715 +- 0.106 |

- phi_MIB, recurrent minus FF: -0.053 (t = -1.54). Recurrent was higher in only 30% of pairs. One-sided p for rec > FF is 0.93; for rec < FF it is 0.067.
- O-information: no difference (p = 0.44).
- TDMI is slightly higher in the recurrent graphs (p = 0.03).

**Verdict: FAIL.** Once reconvergence, edge count and weights are matched, recurrence did not raise synergy under either measure. This is a toy regime: beta = 1, noisy, small N, with the DAG still driven by noise at every node. Nonetheless the prediction "recurrent has substantially higher synergy" is not supported here. O-information is about 0 (slightly redundancy-dominated) in both conditions.

## Test 3: psychedelic analogue (N=10, 10 seeds)

The network has three parts:
- a self-monitoring module M (4 recurrent nodes);
- superficial sensory units (3), which drive deep sensory units (3);
- deep sensory units, which project to M, with weak feedback from M.

The 5-HT2A-like manipulation scales deep-unit input gain by 1.6 and their noise by beta x 0.55 (net row scaling 0.88), and halves deep->M coupling.

| | baseline | 5-HT2A-like | paired p |
|---|---|---|---|
| LZ (mean per channel) | 1.0294 +- 0.006 | 1.0287 +- 0.005 | p(up) = 0.78 |
| LZ (spatiotemporal) | 1.0155 | 1.0128 | p(up) = 0.89 |
| phi_MIB within M | 0.318 +- 0.126 | 0.389 +- 0.145 | **rises**, p(up) = 0.001 |
| O-info within M | 0.0043 | 0.0006 | moves toward synergy, p(down) = 0.02 |
| phi_cut(M \| sensory) | 0.519 +- 0.078 | 0.192 +- 0.033 | falls, p = 0.001 |

**Verdict: FAIL on synergy; INCONCLUSIVE on LZ.**
- Synergy *within* the self-monitoring module rose, under both phi_MIB and O-information. Releasing M from its input lets its intrinsic recurrent dynamics dominate.
- What fell was integration *between* M and the sensory network. That drop is close to built in, because coupling was cut. If DMST's claim is restated as "self-model integration with the rest falls", the result is consistent, but that is a post-hoc reinterpretation and should not be counted as a pass.
- LZ sat at its ceiling (about 1.0, near-random binary activity at beta = 1), so it could not rise. A lower-noise regime (beta of 2-3) is needed before this half of the test means anything.

## Empirical check: psychedelic M/EEG data

The candidate datasets are all far above the 500 MB limit, so nothing was downloaded:
- OpenNeuro **ds003059** (Carhart-Harris et al. LSD multimodal, which includes MEG): 15.4 GB.
- **ds006072** (psilocybin precision functional mapping, fMRI): 3.3 TB.
- ds004253 has been deleted from OpenNeuro (marked duplicate).

**Protocol (to run later):**
- **Data:** ds003059, MEG resting-state sessions, LSD vs placebo, within-subject (n of about 15).
- **Preprocessing:**
  - Source-free sensor level.
  - Band-pass 1-45 Hz, downsample to 250 Hz.
  - ICA artefact removal.
  - 2-s epochs.
- **Channel sets:** frontal sensors (MLF*/MRF*) and posterior sensors (MLO*/MRO*, MLP*/MRP*). Average into 6 frontal and 6 posterior virtual channels by spatial PCA, to keep the covariance well-conditioned.
- **Measures:**
  - (i) Gaussian O-information within frontal, within posterior, and across frontal+posterior. Use the covariance-based closed form, with a lag-1 time-delayed version as well (Gaussian phi_WMS / phi_R, per Mediano et al. 2021).
  - (ii) LZ of median-binarised Hilbert amplitude per channel (Schartner et al. 2017 replication).
- **DMST predictions (pre-registered direction):**
  - LZ increases under LSD (expected; replicates the literature).
  - Synergy (more negative O-info, higher phi) between frontal and posterior sets **decreases** under LSD.
  - Within-frontal synergy, given the toy result above, is **not** predicted to fall. The toy model says the within-module change can go either way.
- **Test:** paired permutation across subjects, with FDR across bands.
- **Falsifier:** frontal-posterior synergy unchanged or increased while LZ rises.

## Overall caveat

These are toy models with 8-12 binary units at a single noise level. They can show only whether a measure *can* separate architectures, never whether brains do. In this run, the predicted separations mostly did **not** appear:
- reconvergence and synergy do come apart, but not in the direction the theory needs;
- matched recurrence gave no synergy advantage;
- the psychedelic manipulation raised within-module synergy.

The results are sensitive to beta, weight sign mix, and the choice of synergy measure (phi_WMS mixes redundancy and synergy). The natural next steps are:
- a beta sweep;
- the redundancy-corrected phi_R or full PhiID synergy;
- larger cerebellar modules that are designed by reconvergent path count rather than pair count.
