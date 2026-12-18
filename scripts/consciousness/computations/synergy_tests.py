"""DMST synergy tests on small stochastic binary networks (exact computation).

Dynamics: parallel (synchronous) noisy-threshold / kinetic-Ising update
    P(x_i(t+1)=1 | x(t)) = sigmoid(beta * (sum_j W_ij s_j(t) + h_i)),  s = 2x-1
The full 2^N x 2^N transition matrix is built exactly; the stationary
distribution pi is found by power iteration; all information quantities are
computed EXACTLY from p(x_t, x_{t+1}) = pi(x_t) T(x_t, x_{t+1}) (no sampling
estimator bias). Only LZ complexity (test 3) uses simulated trajectories.

Measures (bits):
  TDMI(S)       = I(S_t ; S_{t+1})
  phi_cut(A|B)  = TDMI(A u B) - TDMI(A) - TDMI(B)      whole-minus-sum across
                  a given bipartition (Mediano et al. 2019 "phi_WMS" for that cut)
  phi_MIB       = phi_cut at the bipartition minimising phi_cut / min(H(A),H(B))
                  (Balduzzi & Tononi 2008 normalisation), IIT-2.0 style.
  O-info(S)     = (n-2) H(S) + sum_j [H(S_j) - H(S \\ j)]  (Rosas et al. 2019),
                  on the stationary distribution; O < 0 => synergy-dominated.
  reconv        = # ordered node pairs (i!=j) linked by >= 2 distinct simple
                  directed paths of length <= 4.
"""
import itertools, json, math, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))
L = 4

# ---------------------------------------------------------------- dynamics
def states(N):
    return ((np.arange(2 ** N)[:, None] >> np.arange(N)[::-1]) & 1).astype(np.int8)

def transition(W, h, beta):
    N = W.shape[0]
    X = states(N); S = 2 * X - 1
    p1 = 1 / (1 + np.exp(-beta * (S @ W.T + h)))          # (2^N, N)
    T = np.ones((2 ** N, 2 ** N))
    for i in range(N):
        yi = X[:, i][None, :]
        T *= np.where(yi == 1, p1[:, i][:, None], 1 - p1[:, i][:, None])
    return T

def stationary(T, iters=5000, tol=1e-13):
    p = np.full(T.shape[0], 1 / T.shape[0])
    for _ in range(iters):
        q = p @ T
        if np.abs(q - p).sum() < tol: break
        p = q
    return q / q.sum()

def H(p):
    p = p[p > 0]; return float(-(p * np.log2(p)).sum())

class Exact:
    """Exact information quantities for one network."""
    def __init__(self, W, h, beta):
        self.N = W.shape[0]
        self.T = transition(W, h, beta)
        self.pi = stationary(self.T)
        self.J = (self.pi[:, None] * self.T).reshape((2,) * (2 * self.N))  # past axes 0..N-1, future N..2N-1
        self.P = self.pi.reshape((2,) * self.N)
        self._c = {}
    def marg_static(self, S):
        drop = tuple(i for i in range(self.N) if i not in S)
        return self.P.sum(axis=drop).ravel()
    def tdmi(self, S):
        S = tuple(sorted(S))
        if S in self._c: return self._c[S]
        keep = list(S) + [self.N + i for i in S]
        drop = tuple(i for i in range(2 * self.N) if i not in keep)
        j = self.J.sum(axis=drop).reshape(2 ** len(S), 2 ** len(S))
        v = H(j.sum(1)) + H(j.sum(0)) - H(j.ravel())
        self._c[S] = v; return v
    def phi_cut(self, A, B):
        return self.tdmi(tuple(A) + tuple(B)) - self.tdmi(A) - self.tdmi(B)
    def phi_mib(self, S):
        S = list(S); best = None
        for r in range(1, len(S) // 2 + 1):
            for A in itertools.combinations(S, r):
                B = [x for x in S if x not in A]
                if r == len(S) - r and S[0] not in A: continue
                ph = self.phi_cut(A, B)
                norm = min(H(self.marg_static(A)), H(self.marg_static(B))) or 1e-12
                if best is None or ph / norm < best[0]: best = (ph / norm, ph, A)
        return best[1]
    def oinfo(self, S):
        S = list(S); n = len(S)
        o = (n - 2) * H(self.marg_static(S))
        for j in S:
            o += H(self.marg_static([j])) - H(self.marg_static([x for x in S if x != j]))
        return o

def simulate(W, h, beta, T, rng):
    N = W.shape[0]; x = rng.integers(0, 2, N); out = np.empty((T, N), np.int8)
    for t in range(T):
        p = 1 / (1 + np.exp(-beta * (W @ (2 * x - 1) + h)))
        x = (rng.random(N) < p).astype(np.int8); out[t] = x
    return out

def lz76(s):
    """Lempel-Ziv (Kaspar-Schuster) complexity of a binary string, normalised."""
    s = ''.join(map(str, s)); n = len(s); i, k, l, c, kmax = 0, 1, 1, 1, 1
    while True:
        if s[i + k - 1] == s[l + k - 1]:
            k += 1
            if l + k > n: c += 1; break
        else:
            kmax = max(k, kmax); i += 1
            if i == l:
                c += 1; l += kmax
                if l + 1 > n: break
                i, k, kmax = 0, 1, 1
            else: k = 1
    return c * math.log2(n) / n

# ---------------------------------------------------------------- graph
def reconv(W, Lmax=L):
    N = W.shape[0]; A = [np.nonzero(W[:, j])[0] for j in range(N)]  # edge j->i if W[i,j]!=0
    cnt = np.zeros((N, N), int)
    def dfs(src, node, depth, seen):
        for nx in A[node]:
            if nx in seen: continue
            cnt[src, nx] += 1
            if depth + 1 < Lmax: dfs(src, nx, depth + 1, seen | {nx})
    for s in range(N): dfs(s, s, 0, {s})
    np.fill_diagonal(cnt, 0)
    return int((cnt >= 2).sum()), cnt

def reconv_within(W, nodes):
    sub = W[np.ix_(nodes, nodes)]; return reconv(sub)[0]

def signperm_p(d, rng, n=20000):
    d = np.asarray(d); obs = d.mean()
    flips = rng.choice([-1, 1], size=(n, len(d)))
    return float(((flips * d).mean(1) >= obs).mean() + 1 / n)

def tstat(d):
    d = np.asarray(d); return d.mean() / (d.std(ddof=1) / math.sqrt(len(d)))

# ================================================================ TEST 1
def test1(rng, nseeds=10):
    """N=12. Cerebellum-like block C = 3 modules x 2 nodes = 6 nodes?  We use
    C = nodes 0..5 (two 3-node feedforward modules: in->(a,b)->out with dense
    internal reconvergence), cortex block K = nodes 6..11, recurrent.
    Comparison: phi across cut C|rest vs K|rest in two whole-network variants:
      'cereb' variant : region R = cerebellar modules, each joined to cortex by one link in, one link out
      'cortex' variant: region R = a 6-node recurrent densely cross-linked block, same rest.
    Both variants share the same 6-node 'rest' (recurrent cortex) and same
    number of cross-cut edges (4) so only R's internal architecture differs."""
    res = {"cereb": [], "cortex": []}
    for seed in range(nseeds):
        r = np.random.default_rng(1000 + seed)
        N = 12; R = list(range(6)); rest = list(range(6, 12))
        def wr(): return r.uniform(0.6, 1.2)
        base = np.zeros((N, N))
        for i in rest:
            for j in rest:
                if i != j and r.random() < 0.6: base[i, j] = wr() * r.choice([1, 1, -1])
        # cerebellum-like: two modules of 3, each: m0 -> m1, m0 -> m2, m1 -> m2, plus m0->m2 parallel route (reconvergent)
        Wc = base.copy()
        for m in (0, 3):
            a, b, c = m, m + 1, m + 2
            Wc[b, a] = wr(); Wc[c, a] = wr(); Wc[c, b] = wr()
            Wc[a, rest[m // 3]] = wr()          # single input channel from cortex (mossy fibre)
            Wc[rest[3 + m // 3], c] = wr()      # single output channel back (deep nuclei -> thalamocortical)
        # cortex-like region: recurrent densely cross-linked, same cross-cut channels but more of them? keep matched: same 4 cross edges
        Wk = base.copy()
        for i in R:
            for j in R:
                if i != j and r.random() < 0.6: Wk[i, j] = wr() * r.choice([1, 1, -1])
        for m in (0, 1):
            Wk[R[3 * m], rest[m]] = wr(); Wk[rest[3 + m], R[3 * m + 2]] = wr()
        h = np.zeros(N)
        for key, W in (("cereb", Wc), ("cortex", Wk)):
            E = Exact(W, h, beta=1.0)
            res[key].append(dict(
                phi_cut=E.phi_cut(R, rest),
                phi_cut_norm=E.phi_cut(R, rest) / E.tdmi(tuple(range(N))),
                oinfo_R=E.oinfo(R),
                oinfo_xcut=E.oinfo(R[:3] + rest[:3]),
                reconv_R=reconv_within(W, R),
                edges_R=int((W[np.ix_(R, R)] != 0).sum())))
        print("test1 seed", seed, {k: res[k][-1] for k in res}, flush=True)
    return res

# ================================================================ TEST 2
def rand_graph(r, N, E, dag):
    pairs = [(i, j) for i in range(N) for j in range(N) if i != j and (not dag or j < i)]
    idx = r.choice(len(pairs), E, replace=False)
    W = np.zeros((N, N))
    for k in idx:
        i, j = pairs[k]; W[i, j] = r.uniform(0.6, 1.4) * (1 if r.random() < 0.75 else -1)
    return W

def test2(rng, npairs=30, N=8, E=18):
    """Pairs (FF DAG, recurrent) with identical node count, edge count,
    identical weight multiset (recurrent graph receives the FF graph's weights
    permuted), and identical reconvergence count (rejection-matched)."""
    pool = {}
    r = np.random.default_rng(7)
    # recurrent graphs must not be DAGs: require at least one directed cycle
    def has_cycle(W):
        M = (W != 0).astype(int); P = np.eye(N, dtype=int)
        for _ in range(N):
            P = np.minimum(P @ M, 1)
            if np.trace(P) > 0: return True
        return False
    out = []
    tries = 0
    while len(out) < npairs and tries < 200000:
        tries += 1
        Wf = rand_graph(r, N, E, dag=True); rc = reconv(Wf)[0]
        Wr = rand_graph(r, N, E, dag=False)
        if not has_cycle(Wr): continue
        # need a recurrent graph with the same reconv count; keep a pool
        pool.setdefault(reconv(Wr)[0], []).append(Wr)
        if rc in pool and pool[rc]:
            Wr = pool[rc].pop()
            w = Wf[Wf != 0].copy(); r.shuffle(w); Wr = Wr.copy(); Wr[Wr != 0] = w
            Wf = Wf.copy()
            row = []
            for W in (Wf, Wr):
                Ex = Exact(W, np.zeros(N), beta=1.0)
                S = tuple(range(N))
                row.append(dict(phi_mib=Ex.phi_mib(S), oinfo=Ex.oinfo(S),
                                tdmi=Ex.tdmi(S), reconv=reconv(W)[0], edges=int((W != 0).sum())))
            out.append(row); print("test2 pair", len(out), row, flush=True)
    return out

# ================================================================ TEST 3
def test3(rng, nseeds=10):
    """N=10: self-monitoring module M = 0..3 (recurrent), sensory module S:
    superficial 4..6, deep 7..9. Sensory input drives superficial -> deep ->
    M; M recurrent with feedback to deep sensory.
    5-HT2A analogue: deep sensory units get higher gain on their input fields
    and extra noise (lower effective beta via a per-unit temperature), plus the
    deep->M coupling is reduced 50%."""
    rows = []
    for seed in range(nseeds):
        r = np.random.default_rng(3000 + seed)
        N = 10; M = [0, 1, 2, 3]; sup = [4, 5, 6]; deep = [7, 8, 9]
        W = np.zeros((N, N)); wr = lambda: r.uniform(0.6, 1.2)
        for i in M:
            for j in M:
                if i != j and r.random() < 0.75: W[i, j] = wr() * (1 if r.random() < 0.8 else -1)
        for i in sup:
            for j in sup:
                if i != j and r.random() < 0.3: W[i, j] = wr()
        for d in deep:
            for s in sup:
                if r.random() < 0.6: W[d, s] = wr()
        for m in M:
            for d in deep:
                if r.random() < 0.5: W[m, d] = wr()
        for d in deep:
            W[d, M[r.integers(4)]] = 0.5 * wr()
        h = np.zeros(N)
        # temperature per unit is folded into W rows: row_i * g_i; noise = extra additive field noise approximated by lower beta on that row
        def manip(W):
            W2 = W.copy()
            gain = 1.6; noise_scale = 0.55   # deep units: gain up on inputs, but noisier (effective beta scaled down)
            for d in deep: W2[d, :] *= gain * noise_scale  # net row scaling 0.88 (gain partially cancelled by noise)
            for m in M:
                for d in deep: W2[m, d] *= 0.5            # reduced coupling into self-model
            return W2
        res = {}
        for key, Wx in (("base", W), ("psy", manip(W))):
            E = Exact(Wx, h, beta=1.0)
            X = simulate(Wx, h, 1.0, 4000, np.random.default_rng(seed))
            lz = np.mean([lz76(X[:, i]) for i in range(N)])
            lz_spatiotemporal = lz76(X.T.ravel()[:20000])
            res[key] = dict(phi_mib_M=E.phi_mib(M), tdmi_M=E.tdmi(tuple(M)), oinfo_M=E.oinfo(M),
                            phi_M_vs_rest=E.phi_cut(M, sup + deep), lz=lz, lz_st=lz_spatiotemporal,
                            H_global=H(E.pi))
        rows.append(res); print("test3 seed", seed, res, flush=True)
    return rows

# ================================================================ main
def summ(x): x = np.asarray(x, float); return float(x.mean()), float(x.std(ddof=1))

if __name__ == "__main__":
    rng = np.random.default_rng(0)
    R1 = test1(rng); R2 = test2(rng); R3 = test3(rng)
    S = {}
    # ---- test1
    t1 = {k: {m: summ([d[m] for d in R1[k]]) for m in R1[k][0]} for k in R1}
    d = np.array([b["phi_cut"] - a["phi_cut"] for a, b in zip(R1["cereb"], R1["cortex"])])
    t1["paired_diff_phi_cut"] = dict(mean=float(d.mean()), t=float(tstat(d)), p_signflip=signperm_p(d, rng))
    S["test1"] = t1
    # ---- test2
    ff = [p[0] for p in R2]; rc = [p[1] for p in R2]
    t2 = {"ff": {m: summ([x[m] for x in ff]) for m in ff[0]}, "rec": {m: summ([x[m] for x in rc]) for m in rc[0]}}
    for m in ("phi_mib", "oinfo", "tdmi"):
        dd = np.array([b[m] - a[m] for a, b in zip(ff, rc)])
        t2[f"diff_{m}"] = dict(mean=float(dd.mean()), t=float(tstat(dd)), p_signflip_rec_gt_ff=signperm_p(dd, rng),
                               p_signflip_rec_lt_ff=signperm_p(-dd, rng), frac_rec_gt=float((dd > 0).mean()))
    t2["n_pairs"] = len(R2)
    S["test2"] = t2
    # ---- test3
    t3 = {k: {m: summ([row[k][m] for row in R3]) for m in R3[0][k]} for k in ("base", "psy")}
    for m in ("lz", "lz_st", "phi_mib_M", "oinfo_M", "tdmi_M", "phi_M_vs_rest"):
        dd = np.array([row["psy"][m] - row["base"][m] for row in R3])
        t3[f"diff_{m}"] = dict(mean=float(dd.mean()), t=float(tstat(dd)),
                               p_up=signperm_p(dd, rng), p_down=signperm_p(-dd, rng))
    S["test3"] = t3
    json.dump(dict(summary=S, raw=dict(test1=R1, test2=R2, test3=R3)), open(os.path.join(OUT, "results.json"), "w"), indent=1)

    # ---- plots
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
    for i, (m, lab) in enumerate((("reconv_R", "internal reconvergence (pairs)"), ("phi_cut", "phi across cut R|rest (bits)"), ("oinfo_R", "O-info within R (bits)"))):
        for k, c in (("cereb", "#555"), ("cortex", "#1f5fbf")):
            v = [x[m] for x in R1[k]]; ax[i].scatter([k] * len(v), v, color=c, alpha=.7)
        ax[i].set_title(lab, fontsize=9)
    fig.suptitle("Test 1: cerebellum-like vs cortex-like region"); fig.tight_layout(); fig.savefig(os.path.join(OUT, "test1.png"), dpi=130)
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.8))
    for i, m in enumerate(("phi_mib", "oinfo")):
        a = [x[m] for x in ff]; b = [x[m] for x in rc]
        ax[i].scatter(a, b, color="#1f5fbf"); lo, hi = min(a + b), max(a + b); ax[i].plot([lo, hi], [lo, hi], "k--", lw=.8)
        ax[i].set_xlabel(f"feedforward {m}"); ax[i].set_ylabel(f"recurrent {m}")
    fig.suptitle("Test 2: matched pairs (same N, edges, weights, reconvergence)"); fig.tight_layout(); fig.savefig(os.path.join(OUT, "test2.png"), dpi=130)
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.6))
    for i, m in enumerate(("lz", "phi_mib_M", "oinfo_M")):
        for row in R3: ax[i].plot([0, 1], [row["base"][m], row["psy"][m]], color="#444", alpha=.6, marker="o")
        ax[i].set_xticks([0, 1]); ax[i].set_xticklabels(["baseline", "5-HT2A-like"]); ax[i].set_title(m, fontsize=9)
    fig.suptitle("Test 3: psychedelic analogue"); fig.tight_layout(); fig.savefig(os.path.join(OUT, "test3.png"), dpi=130)
    print(json.dumps(S, indent=1))
