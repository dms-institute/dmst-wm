"""Append DMST candidate v0.2 and its first-pass CPB scores. Starts from the v0.1 scorecard; lists only changes."""
import hashlib, json, re
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]; WM = ROOT / "Consciousness_WM"; HERE = Path(__file__).parent
AT, AUTHOR, OWNER = "2026-12-18T06:00:00Z", "claude-opus-5-5", "david"
def rid(r):
    b = {k: v for k, v in r.items() if k != "id"}
    return "sha256:" + hashlib.sha256(json.dumps(b, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode()).hexdigest()
def rec(**kw):
    r = {"at": AT, "author": AUTHOR, "owner": OWNER, "form": "informal", **kw}; r["id"] = rid(r); return r

AXIOMS = [
 "A0 Everything is made of awareness (monism).",
 "A1 Awareness is the capacity to draw distinctions; pure awareness is that capacity with no distinctions drawn.",
 "A2 A quale is awareness made aware of a particular processing. Emotions and goodness or badness are qualia like any other, differing only in which processing and relations awareness is made aware of. Which processing gives which quale (red vs blue, pain vs pleasure) is an empirical NCC question, not part of the theory.",
 "A3 Processing that yields content is integration measured as synergy: information present in a whole and absent from every partition of it, not a raw count of reconverging paths. Integration is assessed across the cut between a candidate region and the rest.",
 "A4 Consciousness is awareness made aware of awareness (meta-awareness). It is carried by integration in a self-monitoring system, separate from first-order integration, so content and meta-awareness can vary independently. Present in waking and lucid dreams, absent in non-lucid dreams.",
 "A5 The next distinction is selected with probability exp(delta RCD)/Z over candidate rewrites, so dynamics are stochastic and depend on current structure.",
 "A6 Candidate reasoning steps are generated unconsciously by RCD-driven search; consciousness places items in working memory and verifies.",
 "A7 A mind is a region whose whole has synergy beyond its parts; separate such regions are separate minds.",
]
S = {}
for line in (HERE / "DMST_SCORECARD.md").read_text().splitlines():
    m = re.match(r"\| (\d{3}) \| ([DCXN]) \| (.*) \|$", line)
    if m: S[m[1]] = (m[2], m[3])
assert len(S) == 100
CH = {
"012":("C","Global content integration can rise while self-monitoring integration falls (A4); predicts reduced frontal/default-mode synergy under psychedelics."),
"021":("C","Integration is assessed across the cut (A3); the cerebellum's parallel, segregated loops likely add little synergy with the rest of the brain. Needs computing on a cerebellar wiring model."),
"023":("D","First-order integration without self-monitoring integration (A4) gives performance without reported visibility."),
"027":("D","Separate first-order and meta-level integration (A4) yields the double dissociation with CPB-023; passes the Lean single-factor elimination."),
"029":("D","Recognition and familiarity are separate processings, hence separable qualia (A2); passes the single-factor elimination."),
"030":("D","See CPB-029."),
"090":("C","Synergy, not reconvergence, is the measure (A3); feedforward nets may reconverge but should show low synergy. Needs a test on matched networks."),
"055":("D","Sensation and its badness are qualia of separate processings (A2); damaging one leaves the other, like CPB-026."),
"060":("D","Wanting and liking are separate processings (A2), so they dissociate."),
"061":("D","Specific musical anhedonia: the processing for musical pleasure is separate from music perception (A2)."),
"062":("D","Physical pain and emotional suffering are separate processings (A2)."),
"074":("D","A felt-error quale without the belief: separate processings (A2)."),
"056":("C","Top-down change to the processing changes the quale (A2); mechanism is NCC."),
"057":("C","Affective qualia of homeostatic processing (A2); the mapping is NCC."),
"058":("C","State-dependent processing (A5) allows adaptation and contrast; not derived."),
"059":("C","A quale of combined processing (A2); which quale is NCC."),
"072":("C","Epistemic feelings are qualia of metacognitive processing (A2)."),
"076":("C","Loss of a specific affective quale with perception intact (A2)."),
"087":("C","Conditioned change in processing changes the quale (A2)."),
"065":("C","Agency is a separate processing, hence a separable quale (A2)."),
}
S.update(CH)
cons = {json.loads(l)["term"]: json.loads(l)["id"] for l in open(WM / "definitions/cpb_constraints.jsonl")}
v1 = next(json.loads(l)["id"] for l in open(WM / "definitions/vocabulary.jsonl") if json.loads(l)["term"] == "dmst_candidate_v0_1")
theory = rec(kind="definition", term="dmst_candidate_v0_2", subkind="word", supersedes=None, slots=[],
    text="DMST candidate v0.2 is the theory of consciousness given by these axioms: " + " ".join(AXIOMS))
W = {"D":"satisfies","C":"is compatible with, but does not yet derive,","X":"conflicts with, unless refined,","N":"does not address"}
hyps = [rec(kind="hypothesis", text=f"DMST candidate v0.2 {W[s]} cpb_{k}. {n}", **{"from":[theory["id"], cons[f"cpb_{k}"]]},
            checked=None, prediction=None, evidence=None) for k,(s,n) in sorted(S.items())]
with open(WM/"definitions/vocabulary.jsonl","a") as f: f.write(json.dumps(theory,ensure_ascii=False)+"\n")
with open(WM/"hypotheses.jsonl","a") as f:
    for h in hyps: f.write(json.dumps(h,ensure_ascii=False)+"\n")
c = Counter(s for s,_ in S.values())
L = ["# DMST candidate v0.2 against CPB v0.3","","First-pass scoring, judged by Claude, not checked. D derives, C compatible but unspecified, X conflicts unless refined, N silent. v0.1 is in DMST_SCORECARD.md.","",
     f"**D {c['D']} · C {c['C']} · X {c['X']} · N {c['N']}**","","## Axioms",""]+[f"- {a}" for a in AXIOMS]+["","## Scores","","| CPB | Score | Reason |","| --- | --- | --- |"]+[f"| {k} | {s} | {n} |" for k,(s,n) in sorted(S.items())]
(HERE/"DMST_SCORECARD_v0_2.md").write_text("\n".join(L)+"\n"); print(dict(c))
