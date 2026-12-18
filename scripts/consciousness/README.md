# Consciousness hypothesis space (CPB v0.3)

The Consciousness Phenomena Benchmark is stated as constraints on a space of theories, not as a checklist.

- A **theory of consciousness** is a point in a space Θ.
- Each phenomenon `CPB-k` defines a constraint `cpb_k`, a predicate on Θ, as a WMFS definition. A definition asserts nothing.
- Whether a phenomenon is real is a separate hypothesis that rests on an observation of the catalog entry. "Every correct theory satisfies `cpb_k`" rests on both.
- A theory is **admissible** when it satisfies every constraint. Each new constraint can only shrink the admissible space (`admissible_mono`).

## Structural eliminations

[`HypothesisSpace.lean`](HypothesisSpace.lean) proves, in core Lean 4 with zero axioms, which whole model classes a single phenomenon removes:

| Lemma | Removes | From |
| --- | --- | --- |
| `not_function_of` | memoryless input models | CPB-033, CPB-054 (bistability), CPB-052 (aftereffects) |
| `not_function_of` | concentration state models | CPB-004 (anesthetic hysteresis) |
| `not_function_of` | responsiveness level models | CPB-002, CPB-006 (unresponsive experience) |
| `double_dissociation_excludes_single_factor` | single factor models | CPB-029 + CPB-030, CPB-023 + CPB-027 |
| `postdiction_excludes_causal_filter` | causal filter models | CPB-037 (postdiction) |

The lemmas are checked. Applying a lemma to a phenomenon is an informal step recorded as an unchecked hypothesis in `Consciousness_WM/hypotheses.jsonl`.

## Files

- `../../Consciousness_WM/`: the world model (108 definitions, 100 observations, 213 hypotheses).
- `phenomena-v0.3.json`: the catalog the observations point to.
- `build_wm.py`: created the world model once. Records are append-only, so add later changes as new records.

## Check

```bash
lean scripts/consciousness/HypothesisSpace.lean
python3 /path/to/world-model/tools/wmfs.py check Consciousness_WM
```

## Open tasks

1. Check each catalog citation against its source and record it as a new observation.
2. Map each remaining phenomenon to a structural lemma, or state the new lemma it needs.
3. Formalize the Stage 2 numerical targets as WMFS predictions with units.
4. Encode a candidate theory, such as DMST or RCD, and record which constraints it satisfies.
