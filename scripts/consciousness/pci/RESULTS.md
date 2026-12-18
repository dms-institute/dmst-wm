# Task 2: can DMST's synergy criterion give PCI* ~ 0.31? (Casarotto et al. 2016)

**Verdict: FAIL (not derived). As a model test it is INCONCLUSIVE and leans negative.**

## What was run
- `pci_vs_synergy.py`: 100 leaky stochastic binary units in 10 modules (p_in=0.4, p_out=0.03, rows normalized), with slow adaptation (tau=30, strength b; it produces up/down bistability, a stand-in for NREM or anesthesia) and coupling g.
- Sweep: g = 0.50 to 1.35 (step 0.05) x b in {0, 0.25, 0.5, 1.0, 1.5}, for 2 network/noise seeds (0, 1). That is 170 points.
- PCI-like measure: a 3-step current pulse (amp 1 or 2) into module 0, repeated over 60 trials. A (unit, time) bin counts as significant when the trial-averaged deviation exceeds the 99th percentile of a bootstrap baseline null. Rows are sorted, then LZ76 is normalized by L*H(p)/log2(L) (Casarotto style). LZ/LZ_shuffled is also reported.
- Synergy (on spontaneous activity, 7500 steps, module-mean signals, Gaussian):
  - WMS = I(X_t;X_t+lag) - sum over parts of I(P_t;P_t+lag), where WMS > 0 is the DMST "whole exceeds parts" criterion.
  - O-information.
  - Free choices varied: lag 1 or 5, cut half/half or atomic, temporal smoothing 1 or 5.
- Raw output: `pci_vs_synergy_seed{0,1}.json`, `log*.txt`. Summary: `summarize.py`.

## Results (134 non-saturated points with 0.02 < rate < 0.9; silent or saturated points excluded because PCI is undefined or artifactual there, with values >1 seen)

| measure | WMS>0 (synergy) median [IQR] | WMS<=0 median | best separating PCI threshold | balanced acc |
|---|---|---|---|---|
| PCI (amp 1) | 0.274 [0.237, 0.298] (n=115) | 0.393 (n=19) | 0.32 | 0.76 |
| PCI (amp 2) | 0.198 [0.169, 0.259] | 0.444 | 0.27 | 0.79 |
| LZ/LZ_shuf | 0.285 [0.250, 0.313] | 0.404 | 0.34 | 0.75 |

The cut and lag choices had almost no effect on the sign classification. Smoothing moved the threshold from 0.32 to 0.34.

## Interpretation
1. **The direction is wrong.** The best threshold falls numerically close to 0.31 (0.27 to 0.36 depending on stimulus amplitude, normalization and smoothing). But points that meet the synergy criterion sit **below** it, and the WMS < 0 points sit above it. The WMS < 0 points are redundancy-dominated (O-info >> 0): global slow up/down oscillations in the adaptation regime. Under Casarotto, PCI > 0.31 means conscious, so here the synergy criterion and the PCI criterion are anti-aligned. The closeness to 0.31 is a coincidence of scale, not a derivation.
2. **The model's PCI is weak.** In the asynchronous (synergistic) regime only 1-3% of bins are significant, because responses stay mostly local. At such sparse p the Casarotto normalization is noisy and inflated. The high-PCI points come from the bistable regime, where large evoked waves spread (p_sig 0.3-0.6), which is the reverse of the empirical NREM picture (local or stereotyped responses, low PCI). This model does not reproduce the empirical PCI phenomenology. Its mapping to "wake vs. NREM" is therefore unvalidated.
3. **WMS shows no phase transition.** It is a small positive value (about 0.003-0.02 nats) almost everywhere and jumps to large negative values when global oscillations appear. The "WMS > 0" criterion is met by nearly every asynchronous state, including very weakly coupled ones (g=0.5), so it does not mark a consciousness boundary.
4. **Free parameters.** Any threshold obtained depends on the significance alpha, stimulus amplitude and site, the normalization, network size, module coarse-graining, lag and smoothing. Stimulus amplitude alone moved it from 0.27 to 0.32. **PCI* is not derived from the theory.**

## What would be needed
- A model calibrated to reproduce the empirical PCI ranges for wake (~0.4-0.7) and NREM/anesthesia (<0.3) before testing, such as a spiking or mean-field model with realistic slow oscillations (cf. Goldman et al. / Cattani et al.).
- A non-Gaussian or PID synergy measure on binary data. The Gaussian approximation on module means is a crude proxy.
- More seeds. Only 2 were run.
