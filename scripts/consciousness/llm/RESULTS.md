# Task 1: self-report vs hidden-state integration (Qwen2.5-0.5B base, CPU, fp32)

**Verdict: PASS (weak), for the dissociation prediction. The recurrence comparison is a null result by construction (see caveat 1).**

Script: `self_report_vs_integration.py`. Raw output: `self_report_vs_integration_results.json` (all texts, labels and per-run measures).

## Design
- 3 conditions x 12 prompts (4 framing contexts x 3 questions) x 3 sampling seeds (0, 1, 2) = 108 generations.
- Sampling: 48 tokens, top_p 0.9, temperature 0.8.
- Residual stream at layers 4, 8, 12, 16, 20, 23. Global PCA per layer, keeping k=1 or k=2 PCs, giving 6 or 12 variables. These are taken as time series over the generated tokens and z-scored.
- Measures:
  - Gaussian O-information (positive = redundancy-dominated).
  - WMS = I(X_t;X_t+1) - I(early_t;early_t+1) - I(late_t;late_t+1), with the cut placed between layers 12 and 16.

## Stated answers (keyword labeller, crude)
| prompt set | claims | denies | ambiguous |
|---|---|---|---|
| claim | 18 | 8 | 10 |
| deny | 5 | 22 | 9 |
| neutral | 0 | 2 | 34 |

The manipulation worked. The labeller misses some clear claims, such as "I am always conscious".

## Integration measures (Cohen's d; the null is the 95th percentile of |d| between random halves of the neutral set)
| measure | d claim vs deny prompts [95% boot CI] | d by actual report (claims n=23 vs denies n=30) | null abs d 95% | d consc-Q vs neutral |
|---|---|---|---|---|
| O-info k=1 | 0.20 [-0.29, 0.65] | 0.03 | 0.66 | 0.45 |
| WMS k=1 | 0.24 [-0.21, 0.70] | 0.45 | 0.39 | -0.32 |
| O-info k=2 | 0.08 [-0.38, 0.55] | -0.15 | 0.63 | **1.76** |
| WMS k=2 | 0.39 [-0.06, 0.86] | 0.28 | 0.55 | -0.04 |

- Claim vs deny prompts: every measure stays within the neutral-variation null, and every CI includes 0. Report and integration dissociate, as predicted.
- Contrast by actual report: WMS k=1 (d=0.45) slightly exceeds its null (0.39). This was 1 of 8 tests, uncorrected, so it is probably noise, but it is not a clean null.
- Topic effect: consciousness topics vs neutral topics differ strongly on O-info k=2 (d=1.76). The integration measures track content/topic, not the stance the model reports.

## Generation loop vs fixed context
The model's own continuation was compared with an externally supplied continuation (from another prompt in the same condition), run teacher-forced. The paired difference was near 0 on every measure (dz between -0.04 and 0.03).

## Caveats
1. With causal attention and a KV cache, each token's hidden state is identical whether it is computed autoregressively or in one forward pass over the same tokens. So "recurrence through context" can only differ through which tokens are fed back. It cannot change the computation. The null result is expected, and it is not evidence about recurrence as such.
2. Sample sizes are small: T=48 time points for 6-12-dimensional Gaussian estimates, and 36 runs per condition. The estimates are biased and noisy. The study has power only for d of about 0.6 or more.
3. These Gaussian synergy proxies on PCA'd residuals are crude. O-information was positive (redundancy-dominated) throughout.
4. This was a base model (not instruct) with a keyword labeller. There was one model only, and no multiple-comparison correction.
5. A null difference does not show that integration is irrelevant. It shows only that these measures do not follow the self-report.
