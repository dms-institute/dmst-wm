"""Append a first-pass scoring of the DMST candidate theory to Consciousness_WM.

D = derives the constraint from the axioms; C = compatible, mechanism not yet specified;
X = conflicts unless the theory is refined; N = silent. All scores are judged, not checked.
"""
import hashlib, json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WM = ROOT / "Consciousness_WM"
AT, AUTHOR, OWNER = "2026-12-18T05:00:00Z", "claude-opus-5-5", "david"

def rid(r):
    b = {k: v for k, v in r.items() if k != "id"}
    return "sha256:" + hashlib.sha256(json.dumps(b, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode()).hexdigest()

def rec(**kw):
    r = {"at": AT, "author": AUTHOR, "owner": OWNER, "form": "informal", **kw}; r["id"] = rid(r); return r

AXIOMS = [
    "A1 Awareness is the capacity to draw distinctions; pure awareness is that capacity with no distinctions drawn.",
    "A2 The amount of content in awareness is graded with processing, where processing is integration: the RCD of a whole exceeding the summed RCD of its parts. A quale is the content produced by a particular processing.",
    "A3 Consciousness is awareness of awareness (meta-awareness): present in waking and lucid dreams, absent in non-lucid dreams; dreamless sleep has awareness with little or no content.",
    "A4 Which distinction is drawn next is sampled with probability exp(delta RCD)/Z over candidate rewrites, so dynamics are stochastic and depend on current structure.",
    "A5 Candidate reasoning steps are generated unconsciously by RCD-driven search; consciousness places items in working memory and verifies.",
    "A6 A mind is a region whose whole RCD exceeds its parts' RCD; separate such regions are separate minds.",
]

S = {
"001":("C","Integration should fall in both fragmented and hypersynchronous dynamics, since neither has reconvergent indirect paths beyond its parts; the PCI* = 0.31 threshold is not derived."),
"002":("D","A1 and A3 tie awareness to distinctions, not motor output, so dreaming and ketamine experience without responsiveness follow."),
"003":("D","Awareness does not depend on motor output (A1, A3)."),
"004":("C","A4 makes state depend on current structure, so hysteresis is allowed and the memoryless elimination is passed; the size of the gap is not predicted."),
"005":("C","Hypersynchrony makes parts redundant, lowering integration (A2); not yet computed."),
"006":("D","Experience without motor output follows from A1 and A3."),
"007":("D","As CPB-006: responsiveness is not the criterion."),
"008":("C","A6 allows regional integration to drop locally; no rule for when it does."),
"009":("D","Contentless waking gaps match awareness with no distinctions drawn (A1)."),
"010":("N","No mechanism for a sedative restoring integration."),
"011":("N","No account of why different interventions converge on the same phenomenology."),
"012":("X","Rising signal complexity with dissolving self-model conflicts with 'consciousness tracks RCD' unless meta-awareness is tied to RCD of a specific self-monitoring region, as already proposed for lucid dreaming."),
"013":("D","Cessation and minimal phenomenal experience match pure awareness (A1)."),
"014":("C","Content from internal processing when input is uniform fits A2's 'content depends on processing, not input'."),
"015":("C","Transitional states fit graded content (A2); no transition dynamics given."),
"016":("N","No account of depersonalization or the posteromedial rhythm."),
"017":("D","Whiteout without distinctions matches pure awareness (A1)."),
"018":("N","No account of suggestion overriding automatic processing."),
"019":("C","REM content with meta-awareness present is allowed by A3; intruder content is not predicted."),
"020":("N","No prediction for a terminal gamma surge."),
"021":("X","A structural RCD would score the densely reconvergent cerebellum high, yet it is not required for consciousness. Needs the dynamical RCD v0.2 to score it low."),
"022":("D","Cutting the corpus callosum leaves two regions whose wholes beat their parts, so two minds (A6)."),
"023":("C","Processing without meta-awareness gives performance without reported visibility (A2, A3); see the double-dissociation note at CPB-027."),
"024":("N","No account of losing half of space."),
"025":("N","No account of the dorsal/ventral split."),
"026":("D","A quale is the content of a particular processing (A2), so ablating that processing removes that quale only."),
"027":("X","Together with CPB-023 this is a double dissociation, which rules out any single-factor model. A single scalar 'consciousness tracks RCD' fails; separate RCD for first-order and meta-level regions passes."),
"028":("N","No role for thalamic or claustral switching."),
"029":("X","With CPB-030, a double dissociation: a single RCD scalar for recognition and familiarity is ruled out (Lean: double_dissociation_excludes_single_factor). Needs capacity-specific integration."),
"030":("X","See CPB-029."),
"031":("N","No account of limb disownership."),
"032":("C","Content from internal processing after deafferentation fits A2."),
"033":("C","A4's stochastic selection with structure-dependent weights permits alternation and passes the memoryless elimination; dwell-time statistics are not derived."),
"034":("C","A partition-function selection rule (A4) can produce sharp, nonlinear transitions; not computed."),
"035":("C","Path ensembles up to length L give a natural integration window; L is not fixed."),
"036":("C","Consciousness gates working memory (A5), so unattended items go unreported; no prediction of which."),
"037":("C","Integration over a path ensemble spanning a window passes the causal-filter elimination if experience is assigned after the window closes; not specified."),
"038":("N","No account of suppression and breakthrough timing."),
"039":("N","No role for oscillatory phase."),
"040":("D","Consciousness is defined without reference to report (A3)."),
"041":("N","No account of chronostasis."),
"042":("N","No account of saccadic suppression."),
"043":("C","Adaptation-driven fading is allowed by structure-dependent dynamics (A4); not derived."),
"044":("N","No account of subjective duration."),
"045":("N","No account of filling-in."),
"046":("C","Cross-modal integration fits A2; illusion direction is not predicted."),
"047":("C","Stable atypical processing yields stable atypical qualia (A2)."),
"048":("C","Graded imagery fits graded processing (A2); no mechanism."),
"049":("C","Content from processing, not input (A2), allows phantom limbs; mirror-box relief is not derived."),
"050":("N","No account of individual differences in color constancy."),
"051":("N","No account of priors overriding stereo depth."),
"052":("C","Structure-dependent dynamics pass the memoryless elimination; aftereffect direction is not derived."),
"053":("N","No account of prism recalibration."),
"054":("C","As CPB-033."),
"055":("N","DMST has no valence primitive, so sensory-affective dissociation is not addressed."),
"056":("N","No valence primitive."),
"057":("N","No valence primitive."),
"058":("N","No valence primitive."),
"059":("N","No valence primitive."),
"060":("N","No valence primitive."),
"061":("N","No valence primitive."),
"062":("N","No valence primitive."),
"063":("N","No account of body ownership."),
"064":("D","Lucid dreaming is the defining case of meta-awareness returning within REM (A3)."),
"065":("C","The earlier definition, consciousness as agency of awareness, suggests agency is separable; not derived."),
"066":("D","Memory is an add-on to processing, not part of it, so consciousness without episodic memory follows."),
"067":("D","Meta-awareness is processing of processing, separate from first-order processing (A3), so confidence can dissociate from accuracy."),
"068":("N","No account of perspective shifts."),
"069":("C","Candidate steps generated unconsciously (A5) allow post-hoc narratives; not derived."),
"070":("N","No account of thought insertion."),
"071":("C","High first-order processing with reduced meta-awareness fits A2 and A3."),
"072":("N","No account of epistemic feelings."),
"073":("N","No account of aberrant salience."),
"074":("N","No valence primitive."),
"075":("N","No account of phantom sensory gain."),
"076":("N","No account of loss of felt aliveness."),
"077":("C","Complex processing without meta-awareness fits A3."),
"078":("D","Unconscious RCD-driven search followed by conscious verification (A5) predicts sudden insight after incubation."),
"079":("N","No derivation of the ~3-4 item limit."),
"080":("N","No account of semantic satiation."),
"081":("N","No role for cardiac signals."),
"082":("N","No role for respiration."),
"083":("C","Awareness without recallable content fits memory being an add-on."),
"084":("D","Meta-awareness in REM (A3) permits two-way communication."),
"085":("D","Content depends on processing, not input channel (A2)."),
"086":("N","No account of mirror-touch."),
"087":("N","No valence primitive."),
"088":("C","Local drops in regional integration (A6) allow microsleeps."),
"089":("D","Processing, not cortex, is the criterion (A2), so convergent architectures can be conscious."),
"090":("X","RCD counts indirect reconvergent paths, which feedforward DAGs also have, so RCD may not separate feedforward from recurrent processing. Needs a test on matched networks."),
"091":("N","No developmental prediction."),
"092":("D","Each hemisphere can be its own region of integration (A6)."),
"093":("C","A temperature-free partition function (A4) may sit near criticality; not derived."),
"094":("N","No localization prediction to adjudicate."),
"095":("D","Graded content with processing (A2) predicts small but non-zero content in insects."),
"096":("D","As CPB-095."),
"097":("D","Whether arms form separate minds is set by whether their wholes beat their parts (A6)."),
"098":("D","One hemisphere carries enough integration (A2, A6)."),
"099":("C","Direct stimulation changes processing, so content changes (A2); not derived."),
"100":("C","Graded content (A2) predicts some content in organoids; a testable but uncomputed claim."),
}
assert len(S) == 100

cons = {json.loads(l)["term"]: json.loads(l)["id"] for l in open(WM / "definitions/cpb_constraints.jsonl")}
theory = rec(kind="definition", term="dmst_candidate_v0_1", subkind="word", supersedes=None,
    slots=[], text="DMST candidate v0.1 is the theory of consciousness given by these axioms, taken from DMST_WM: " + " ".join(AXIOMS))
WORD = {"D": "satisfies", "C": "is compatible with, but does not yet derive,", "X": "conflicts with, unless refined,", "N": "does not address"}
hyps = [rec(kind="hypothesis", text=f"DMST candidate v0.1 {WORD[s]} cpb_{k}. {note}",
            **{"from": [theory["id"], cons[f"cpb_{k}"]]}, checked=None, prediction=None, evidence=None)
        for k, (s, note) in sorted(S.items())]

with open(WM / "definitions/vocabulary.jsonl", "a") as f: f.write(json.dumps(theory, ensure_ascii=False) + "\n")
with open(WM / "hypotheses.jsonl", "a") as f:
    for h in hyps: f.write(json.dumps(h, ensure_ascii=False) + "\n")

from collections import Counter
c = Counter(s for s, _ in S.values())
lines = ["# DMST candidate v0.1 against CPB v0.3", "",
 "First-pass scoring, judged by Claude, not checked. D derives, C compatible but unspecified, X conflicts unless refined, N silent.", "",
 f"**D {c['D']} · C {c['C']} · X {c['X']} · N {c['N']}**", "", "## Axioms", ""] + [f"- {a}" for a in AXIOMS] + \
 ["", "## Scores", "", "| CPB | Score | Reason |", "| --- | --- | --- |"] + \
 [f"| {k} | {s} | {n} |" for k, (s, n) in sorted(S.items())]
(Path(__file__).parent / "DMST_SCORECARD.md").write_text("\n".join(lines) + "\n")
print(dict(c))
