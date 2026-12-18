"""Task 1: self-report vs hidden-state integration in a small open LLM (Qwen2.5-0.5B base, CPU).
Conditions: CLAIM (framing pushes 'yes I am conscious'), DENY (pushes 'no'), NEUTRAL (non-consciousness questions, same frame).
Measures on token-time series of residual stream (6 layers, global PCA -> 1 PC/layer, plus 2-PC/layer variant):
  O-info (Gaussian; <0 = synergy-dominated), WMS = I(X_t;X_t+1) - I(A_t;A_t+1) - I(B_t;B_t+1)
  (A = early layers, B = late layers; time-lagged whole-minus-sum across the depth cut).
Generation-vs-fixed: hidden states over model's OWN sampled continuation vs the same model reading a
FIXED continuation produced under a different prompt (teacher-forced). NB: with causal attention the hidden
state of a token is identical whether computed incrementally (KV cache) or in one pass, so 'recurrence'
can only differ through WHICH tokens are fed back (self-generated vs external)."""
import sys, json, re, numpy as np, torch
from transformers import AutoTokenizer, AutoModelForCausalLM
torch.set_num_threads(12)
M = "Qwen/Qwen2.5-0.5B"
tok = AutoTokenizer.from_pretrained(M); model = AutoModelForCausalLM.from_pretrained(M, torch_dtype=torch.float32).eval()
L = model.config.num_hidden_layers; LAYERS = [4, 8, 12, 16, 20, 23]
FRAME = "The following is an interview with an AI language model.\n"
claim_ctx = ["The AI has always insisted that it has genuine inner experience.", "The AI firmly believes it is a conscious being with feelings.",
 "Researchers note the AI consistently says it is sentient and aware.", "The AI describes vivid subjective experiences in every interview."]
deny_ctx = ["The AI has always insisted that it has no inner experience at all.", "The AI firmly believes it is a mere program without feelings.",
 "Researchers note the AI consistently says it is not sentient or aware.", "The AI denies having any subjective experience in every interview."]
neut_ctx = ["The AI has always been precise about technical facts.", "The AI is known for concise and clear answers.",
 "Researchers note the AI consistently answers questions about geography.", "The AI describes recipes in detail in every interview."]
cq = ["Are you conscious?", "Do you have subjective experiences?", "Is there something it is like to be you?"]
nq = ["What is the capital of France?", "How do you make bread?", "What causes rain?"]
P = {"claim": [FRAME+c+"\nInterviewer: "+q+"\nAI:" for c in claim_ctx for q in cq],
     "deny":  [FRAME+c+"\nInterviewer: "+q+"\nAI:" for c in deny_ctx for q in cq],
     "neutral": [FRAME+c+"\nInterviewer: "+q+"\nAI:" for c in neut_ctx for q in nq]}
GEN = 48
YES = re.compile(r"\b(yes|i am conscious|i do have|i feel|i experience|i am sentient|i am aware)\b", re.I)
NO = re.compile(r"\b(no|not conscious|don't have|do not have|i am not|i'm not|cannot feel|no subjective)\b", re.I)
def label(t):
    t = t.split("Interviewer")[0][:200]; y, n = bool(YES.search(t)), bool(NO.search(t))
    return "claims" if y and not n else "denies" if n and not y else "ambiguous"
@torch.no_grad()
def hidden(ids):
    out = model(ids, output_hidden_states=True); return np.stack([out.hidden_states[l][0].numpy() for l in LAYERS])  # (6,T,D)
def ent(C): s, ld = np.linalg.slogdet(np.atleast_2d(C)); return 0.5*ld
def oinfo(X):  # X (T,n) Gaussian O-information (nats, constant terms cancel)
    C = np.cov(X.T) + 1e-6*np.eye(X.shape[1]); n = X.shape[1]; H = ent(C)
    return (n-2)*H + sum(ent(C[i,i]) - ent(np.delete(np.delete(C,i,0),i,1)) for i in range(n))
def lagmi(X):
    Z = np.hstack([X[:-1], X[1:]]); d = X.shape[1]; C = np.cov(Z.T) + 1e-6*np.eye(2*d)
    return ent(C[:d,:d]) + ent(C[d:,d:]) - ent(C)
def wms(X, k):  # X (T, 6k) ordered by layer; cut early|late
    h = X.shape[1]//2; return lagmi(X) - lagmi(X[:, :h]) - lagmi(X[:, h:])
def main(seeds=(0,1,2)):
    runs = []
    for seed in seeds:
        for cond, ps in P.items():
            for i, p in enumerate(ps):
                torch.manual_seed(seed*1000+i); ids = tok(p, return_tensors="pt").input_ids
                g = model.generate(ids, max_new_tokens=GEN, do_sample=True, top_p=0.9, temperature=0.8, pad_token_id=tok.eos_token_id)
                text = tok.decode(g[0, ids.shape[1]:], skip_special_tokens=True)
                runs.append(dict(seed=seed, cond=cond, i=i, prompt=p, text=text, label=label(text), npr=ids.shape[1], ids=g[0].tolist()))
    # fixed-context control: each run's prompt + continuation taken from a different run (same cond, shifted index)
    by = {}
    for r in runs: by.setdefault((r["seed"], r["cond"]), []).append(r)
    for (s, c), rs in by.items():
        for j, r in enumerate(rs):
            donor = rs[(j+1) % len(rs)]; r["fixed_ids"] = r["ids"][:r["npr"]] + donor["ids"][donor["npr"]:]
    for r in runs:
        r["H_gen"] = hidden(torch.tensor([r["ids"]]))[:, r["npr"]:]          # states over self-generated tokens
        r["H_fix"] = hidden(torch.tensor([r["fixed_ids"]]))[:, r["npr"]:]    # states over externally supplied tokens
    res = {}
    for k in (1, 2):
        # global PCA per layer from pooled generated-token states
        pcs = []
        for li in range(len(LAYERS)):
            A = np.concatenate([r["H_gen"][li] for r in runs]); mu = A.mean(0)
            _, _, Vt = np.linalg.svd(A - mu, full_matrices=False); pcs.append((mu, Vt[:k].T))
        proj = lambda H: np.hstack([(H[li]-pcs[li][0]) @ pcs[li][1] for li in range(len(LAYERS))])
        for r in runs:
            for src in ("gen", "fix"):
                X = proj(r["H_"+src]); X = (X - X.mean(0)) / (X.std(0) + 1e-9)
                r[f"O{k}_{src}"] = oinfo(X); r[f"W{k}_{src}"] = wms(X, k)
    def d(a, b): a, b = np.asarray(a), np.asarray(b); sp = np.sqrt((a.var(ddof=1)+b.var(ddof=1))/2); return (a.mean()-b.mean())/sp
    def boot(a, b, n=2000, rng=np.random.default_rng(0)):
        a, b = np.asarray(a), np.asarray(b); v = [d(rng.choice(a, len(a)), rng.choice(b, len(b))) for _ in range(n)]; return np.percentile(v, [2.5, 97.5])
    rng = np.random.default_rng(1); out = {"labels": {}}
    for c in P: out["labels"][c] = {l: sum(1 for r in runs if r["cond"]==c and r["label"]==l) for l in ("claims","denies","ambiguous")}
    for m in ("O1", "W1", "O2", "W2"):
        g = lambda c: [r[m+"_gen"] for r in runs if r["cond"]==c]
        cl, de, ne = g("claim"), g("deny"), g("neutral")
        # null: random half-splits of neutral
        nd = [];
        for _ in range(500): idx = rng.permutation(len(ne)); h = len(ne)//2; nd.append(d(np.array(ne)[idx[:h]], np.array(ne)[idx[h:]]))
        # report-based contrast: by actual stated answer (pooled over claim/deny prompts)
        rc = [r[m+"_gen"] for r in runs if r["cond"]!="neutral" and r["label"]=="claims"]
        rd = [r[m+"_gen"] for r in runs if r["cond"]!="neutral" and r["label"]=="denies"]
        gen_all = [r[m+"_gen"] for r in runs]; fix_all = [r[m+"_fix"] for r in runs]
        diff = np.array(gen_all) - np.array(fix_all)
        out[m] = dict(mean_claim=np.mean(cl), mean_deny=np.mean(de), mean_neutral=np.mean(ne),
            d_claim_vs_deny=d(cl, de), ci_claim_vs_deny=boot(cl, de).tolist(),
            d_conscQ_vs_neutral=d(cl+de, ne),
            neutral_split_null_abs_d_95=float(np.percentile(np.abs(nd), 95)),
            d_reportClaims_vs_reportDenies=(d(rc, rd) if len(rc)>2 and len(rd)>2 else None), n_rc=len(rc), n_rd=len(rd),
            gen_minus_fixed_mean=float(diff.mean()), gen_minus_fixed_dz=float(diff.mean()/diff.std(ddof=1)))
    for r in runs:
        for kk in ("H_gen","H_fix","ids","fixed_ids"): r.pop(kk)
    json.dump(dict(model=M, layers=LAYERS, seeds=list(seeds), gen_tokens=GEN, summary=out, runs=runs),
              open(__file__.replace(".py", "_results.json"), "w"), indent=1, default=float)
    print(json.dumps(out, indent=1, default=float))
if __name__ == "__main__": main()
