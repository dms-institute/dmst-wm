"""Append blind-scoring and computational-test results to Consciousness_WM as observations."""
import hashlib, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]; WM = ROOT/"Consciousness_WM"; H = Path(__file__).parent
AT="2026-12-18T08:00:00Z"
def rid(r):
    b={k:v for k,v in r.items() if k!="id"}
    return "sha256:"+hashlib.sha256(json.dumps(b,sort_keys=True,separators=(",",":"),ensure_ascii=False).encode()).hexdigest()
BASE="https://git.dmsinstitute.org/DMSI/dmst-wm/src/branch/main/scripts/consciousness/"
O=[
("rivals/BLIND_SCORES.md","Blind scoring by a fresh agent (titles plus literature, theory anonymized): IIT 4.0 D14 C41 X1 N44; GNW D11 C60 X4 N25; HOT D7 C54 X3 N36; DMST v0.2 D18 C59 X0 N23. Judged, not checked; DMST's high C count reflects broad axioms.","mixed"),
("computations/RESULTS.md","Toy-network test (8-12 binary units, exact phi_WMS): a cerebellum-like segregated block showed higher synergy across the cut than a cortex-like recurrent block (0.358 vs 0.263 bits). Contrary to the DMST v0.2 prediction for CPB-021; phi_WMS may count one-way transmission as synergy.","contradicts"),
("computations/RESULTS.md","Toy-network test: recurrent and feedforward networks matched on nodes, edges, weights and reconvergence did not differ in favour of recurrent (phi_MIB 0.500 vs 0.553, 30 pairs). Contrary to the DMST v0.2 prediction for CPB-090 under phi_WMS.","contradicts"),
("computations/RESULTS.md","Toy psychedelic analogue: synergy within the self-monitoring module rose (phi_MIB 0.318 to 0.389) rather than fell; Lempel-Ziv complexity was at ceiling. Contrary to the DMST v0.2 prediction for CPB-012 in this model.","contradicts"),
("llm/RESULTS.md","Qwen2.5-0.5B pushed to claim vs deny consciousness (108 generations): hidden-state O-information and WMS did not differ by condition (all |d| <= 0.39, CIs include 0); they did differ by topic (d = 1.76). Consistent with self-report dissociating from internal integration; underpowered below d about 0.6.","supports"),
("pci/RESULTS.md","100-unit stochastic cortical model: the synergy > 0 criterion and PCI point opposite ways (synergy > 0 states have median PCI 0.27, synergy <= 0 states 0.39); best dividing threshold 0.27-0.36 depends on free parameters. PCI* = 0.31 is not derived by DMST v0.2.","contradicts"),
]
with open(WM/"observations.jsonl","a") as f:
    for p,t,a in O:
        r={"at":AT,"author":"claude-opus-5-5","owner":"david","form":"informal","kind":"observation","text":t,
           "link":BASE+p,"link_sha256":hashlib.sha256((H/p).read_bytes()).hexdigest(),"measured":None,"agreement":None}
        r["text"]+=f" Agreement with DMST: {a}."
        r["id"]=rid(r); f.write(json.dumps(r,ensure_ascii=False)+"\n")
