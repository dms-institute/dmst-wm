"""Build Consciousness_WM (WMFS 0.1) from the CPB v0.3 catalog.

Run once to create the folder. WMFS records are append-only, so later changes
must be appended as new records rather than by rerunning this script.
"""
import hashlib, json, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
OUT = ROOT / "Consciousness_WM"
CAT = HERE / "phenomena-v0.3.json"
AT = "2026-12-18T04:00:00Z"
AUTHOR = "claude-opus-5-5"
OWNER = "david"
LINK = "https://dmsinstitute.org/research/consciousness/phenomena.json"
LEAN = "scripts/consciousness/HypothesisSpace.lean"


def canonical(v):
    return json.dumps(v, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode()


def rid(r):
    return "sha256:" + hashlib.sha256(canonical({k: v for k, v in r.items() if k != "id"})).hexdigest()


def rec(**kw):
    r = {"at": AT, "author": AUTHOR, "owner": OWNER, "form": "informal", **kw}
    r["id"] = rid(r)
    return r


def definition(term, text, slots=(), subkind="word"):
    return rec(kind="definition", term=term, text=text, subkind=subkind,
               slots=[{"name": n, "type": t} for n, t in slots], supersedes=None)


def hypothesis(text, frm=(), checked=None, prediction=None, evidence=None):
    return rec(kind="hypothesis", text=text, **{"from": list(frm)}, checked=checked,
               prediction=prediction, evidence=evidence)


def observation(text):
    return rec(kind="observation", text=text, link=LINK, link_sha256=SHA,
               measured=None, agreement=None)


cat = json.loads(CAT.read_text())
SHA = hashlib.sha256(CAT.read_bytes()).hexdigest()
P = {p["id"]: p for p in cat["phenomena"]}
TH = ("T", "theory of consciousness")

# Vocabulary.
theory = definition("theory of consciousness", "A theory of consciousness is a fixed set of axioms or dynamical principles together with the rule that maps a described situation to the conscious states and reports it predicts.")
constraint = definition("constraint", "A constraint is a predicate on theories of consciousness: each theory satisfies it or does not.")
admissible = definition("admissible", "A theory T is admissible under a constraint set C when T satisfies every constraint in C. Formalized as CPB.Admissible.", [TH, ("C", "constraint set")])
memoryless = definition("memoryless input model", "A theory T is a memoryless input model when it predicts the percept at each moment as a fixed function of the sensory input at that moment.", [TH])
conc_model = definition("concentration state model", "A theory T is a concentration state model when it predicts the global conscious state as a fixed function of the current anesthetic concentration.", [TH])
resp_model = definition("responsiveness level model", "A theory T is a responsiveness level model when it predicts whether experience is present as a fixed function of behavioral responsiveness.", [TH])
single = definition("single factor model", "A theory T is a single factor model for two capacities when both are predicted as monotone functions of one underlying level.", [TH])
causal = definition("causal filter model", "A theory T is a causal filter model when it predicts the percept at time t from sensory input up to time t only.", [TH])
vocab = [theory, constraint, admissible, memoryless, conc_model, resp_model, single, causal]

cons, obs, hyps = [], [], []
phen, bind = {}, {}
for p in cat["phenomena"]:
    n = p["id"].split("-")[1]
    d = definition(f"cpb_{n}", f"A theory T satisfies cpb_{n} ({p['title']}) when it meets this requirement: {p['qualitative_constraint']} Stage 2 target: {p['numerical_target']}", [TH])
    o = observation(f"The CPB v0.3 catalog entry {p['id']} states: {p['finding']} It cites {'; '.join(p['citations'])}. The cited sources were not checked when this record was written.")
    h = hypothesis(f"{p['finding']} (as reported in CPB v0.3 entry {p['id']})", [o["id"]])
    b = hypothesis(f"Every correct theory of consciousness satisfies cpb_{n}.", [h["id"], d["id"]])
    cons.append(d); obs.append(o); hyps += [h, b]
    phen[p["id"]], bind[p["id"]] = h, b

def lean_thm(name, text):
    return hypothesis(text, [admissible["id"]], checked={"verifier": "lean4", "ref": f"{LEAN}#CPB.{name}"})

thm = {
    "cons": lean_thm("admissible_cons", "Adding one constraint intersects the admissible space with that constraint."),
    "mono": lean_thm("admissible_mono", "Adding constraints can only shrink the admissible space."),
    "viol": lean_thm("violation_excludes", "A theory that violates one constraint in a set is not admissible under that set."),
    "nf": lean_thm("not_function_of", "If two cases agree on a quantity x but differ on a quantity y, no function predicts y from x."),
    "dd": lean_thm("double_dissociation_excludes_single_factor", "A double dissociation between two capacities rules out every model in which both are monotone functions of one underlying level."),
    "pd": lean_thm("postdiction_excludes_causal_filter", "If percepts at time t differ between two runs whose inputs agree up to t, no causal filter predicts the percept."),
}
hyps += list(thm.values())

elim = [
    (["CPB-033", "CPB-054"], memoryless, "nf", "No memoryless input model satisfies the bistable perception constraints, because a constant stimulus is followed by alternating percepts."),
    (["CPB-052"], memoryless, "nf", "No memoryless input model satisfies cpb_052, because the same test stimulus is perceived differently after adaptation."),
    (["CPB-004"], conc_model, "nf", "No concentration state model satisfies cpb_004, because induction and emergence occur at different concentrations."),
    (["CPB-002", "CPB-006"], resp_model, "nf", "No responsiveness level model satisfies cpb_002 and cpb_006, because unresponsive subjects can report experience (dreaming, ketamine, locked-in syndrome) while other unresponsive subjects report none."),
    (["CPB-029", "CPB-030"], single, "dd", "No single factor model of overt face recognition and affective familiarity satisfies cpb_029 and cpb_030, because prosopagnosia and Capgras delusion dissociate the two in opposite directions."),
    (["CPB-023", "CPB-027"], single, "dd", "No single factor model of visual performance and reported visual awareness satisfies cpb_023 and cpb_027, because blindsight and Anton's syndrome dissociate the two in opposite directions."),
    (["CPB-037"], causal, "pd", "No causal filter model satisfies cpb_037, because a later stimulus changes how an earlier one is perceived."),
]
for ids, cls, t, text in elim:
    hyps.append(hypothesis(text, [phen[i]["id"] for i in ids] + [cls["id"], thm[t]["id"]]))

OUT.mkdir(exist_ok=False)
(OUT / "definitions").mkdir()
(OUT / "wmfs.json").write_text(json.dumps({"format": "0.1", "name": "WM Consciousness", "owner": OWNER}, indent=2) + "\n")
def dump(path, rs): path.write_text("".join(json.dumps(r, ensure_ascii=False) + "\n" for r in rs))
dump(OUT / "definitions" / "vocabulary.jsonl", vocab)
dump(OUT / "definitions" / "cpb_constraints.jsonl", cons)
dump(OUT / "observations.jsonl", obs)
dump(OUT / "hypotheses.jsonl", hyps)
(OUT / "archived-ids.txt").write_text("")
print(len(vocab) + len(cons), "definitions,", len(obs), "observations,", len(hyps), "hypotheses")
