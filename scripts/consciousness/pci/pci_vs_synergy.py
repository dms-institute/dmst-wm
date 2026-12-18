"""Task 2: PCI-like index vs whole-minus-sum synergy in a stochastic modular network with adaptation.
Units: N binary stochastic leaky units in M modules (see run()); a = slow adaptation, strength b.
b (adaptation) induces up/down bistability (NREM/anesthesia-like); g is coupling.
PCI: stimulate one module (force on) over many trials, mark (unit,time) significant if trial-avg response exceeds
pre-stim baseline per unit (bootstrap alpha), sort rows, LZ76 complexity normalized by L*H(p)/log2(L) (Casarotto 2016 style).
Synergy: on spontaneous activity, module-mean time series X (M dims), Gaussian
 WMS = I(X_t;X_t+lag) - sum_parts I(P_t;P_t+lag) over a bipartition (positive = whole carries info absent from parts),
 and O-information (negative = synergy-dominated)."""
import numpy as np, json, sys, itertools
def net(N, M, rng, pin=0.4, pout=0.03):
    mod = np.repeat(np.arange(M), N//M); same = mod[:,None]==mod[None,:]
    W = (rng.random((N,N)) < np.where(same, pin, pout)).astype(float); np.fill_diagonal(W, 0)
    W /= np.maximum(W.sum(1, keepdims=True), 1); return W, mod
def run(W, g, b, T, rng, beta=8., theta=0.35, tau=30., taum=4., noise=0.25, stim=None, s0=None, amp=1.0):
    """Leaky stochastic units: v <- v + (-v + g*W s - b*a + noise)/taum ; p_on = sigmoid(beta*(v-theta)); a slow adaptation."""
    N = len(W); s = (rng.random(N)<0.1).astype(float) if s0 is None else s0[0].copy()
    v = np.zeros(N) if s0 is None else s0[1].copy(); a = np.zeros(N) if s0 is None else s0[2].copy(); S = np.zeros((T,N), np.int8)
    for t in range(T):
        I = g*(W@s) - b*a + noise*rng.standard_normal(N)
        if stim is not None and t in stim[0]: I[stim[1]] += amp
        v += (-v + I)/taum
        s = (rng.random(N) < 1/(1+np.exp(-beta*(v-theta)))).astype(float); a += (s - a)/tau; S[t] = s
    run.last = (s, v, a); return S
def lz76(x):
    n=len(x); i,k,l,c,km=0,1,1,1,1
    while True:
        if x[i+k-1]==x[l+k-1]:
            k+=1
            if l+k>n: c+=1; break
        else:
            km=max(k,km); i+=1
            if i==l:
                c+=1; l+=km
                if l+1>n: break
                i,k,km=0,1,1
            else: k=1
    return c
def pci(W, mod, g, b, rng, trials=60, pre=40, post=60, alpha=0.01, nboot=200, amp=1.0):
    N = len(W); stim_units = np.where(mod==0)[0]; R = np.zeros((trials, pre+post, N))
    run(W, g, b, 300, rng); s0 = run.last
    for k in range(trials):
        S = run(W, g, b, 200+pre+post, rng, stim=(set(range(200+pre, 200+pre+3)), stim_units), s0=s0, amp=amp); R[k] = S[200:]; s0 = run.last
    avg = R.mean(0); base = R[:, :pre]
    # bootstrap null of trial-avg at a random baseline time: max over baseline per unit (Casarotto-style max-stat)
    null = np.zeros((nboot, N))
    for j in range(nboot):
        idx = rng.integers(0, trials, trials); tt = rng.integers(0, pre, trials)
        null[j] = np.abs(base[idx, tt] - base.mean((0,1))).mean(0)
    thr = np.quantile(null, 1-alpha, axis=0)
    SS = (np.abs(avg[pre:] - base.mean((0,1))) > thr).T.astype(int)  # units x post-time (exclude forced bins)
    SS = SS[np.argsort(SS.sum(1))]; x = SS.flatten(order="F"); L = len(x); p = x.mean()
    if p == 0 or p == 1: return 0.0, p, 0.0
    H = -p*np.log2(p) - (1-p)*np.log2(1-p); c = lz76(x)
    c_shuf = np.mean([lz76(rng.permutation(x)) for _ in range(3)])
    return c*np.log2(L)/(L*H), p, c/c_shuf   # (Casarotto-normalized PCI, fraction significant, LZ/LZ_shuffled)
def ent(C): return 0.5*np.linalg.slogdet(np.atleast_2d(C))[1]
def lagmi(X, lag):
    Z = np.hstack([X[:-lag], X[lag:]]); d = X.shape[1]; C = np.cov(Z.T)+1e-6*np.eye(2*d); return ent(C[:d,:d])+ent(C[d:,d:])-ent(C)
def oinfo(X):
    C = np.cov(X.T)+1e-6*np.eye(X.shape[1]); n=X.shape[1]
    return (n-2)*ent(C)+sum(ent(C[i,i])-ent(np.delete(np.delete(C,i,0),i,1)) for i in range(n))
def synergy(S, mod, M, lag=1, cut="half", smooth=1):
    X = np.stack([S[:, mod==m].mean(1) for m in range(M)], 1).astype(float)
    if smooth>1: X = np.array([X[i:i+smooth].mean(0) for i in range(0, len(X)-smooth, smooth)])
    X = X[:, X.std(0)>1e-9]; X = (X-X.mean(0))/X.std(0); m = X.shape[1]
    if m < 2: return np.nan, np.nan
    parts = [list(range(m//2)), list(range(m//2, m))] if cut=="half" else [[i] for i in range(m)]
    return lagmi(X, lag) - sum(lagmi(X[:, p], lag) for p in parts), oinfo(X)
def main(seed=0):
    rng = np.random.default_rng(seed); N, M = 100, 10; W, mod = net(N, M, rng)
    gs = np.round(np.arange(0.5, 1.36, 0.05), 2); bs = [0., 0.25, 0.5, 1.0, 1.5]; rows = []
    for g in gs:
        for b in bs:
            S = run(W, g, b, 8000, rng)[500:]
            row = dict(g=float(g), b=b, rate=float(S.mean()))
            row["PCI"], row["p_sig"], row["LZ_rel"] = pci(W, mod, g, b, rng)
            row["PCI_amp2"], row["p_sig_amp2"], _ = pci(W, mod, g, b, rng, amp=2.0)
            for lag, cut, sm in [(1,"half",1),(1,"atomic",1),(5,"half",1),(1,"half",5)]:
                w, o = synergy(S, mod, M, lag, cut, sm); row[f"WMS_l{lag}_{cut}_s{sm}"] = float(w); row[f"O_s{sm}"] = float(o)
            rows.append(row); print({k:(round(v,3) if isinstance(v,float) else v) for k,v in row.items()}, flush=True)
    json.dump(dict(seed=seed, N=N, M=M, rows=rows), open(__file__.replace(".py", f"_seed{seed}.json"), "w"), indent=1)
if __name__ == "__main__": main(int(sys.argv[1]) if len(sys.argv)>1 else 0)
