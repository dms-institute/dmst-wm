// Exact Detailed-Balance Single-Link Causal Set Monte Carlo (Surya / Henson reversible moves).
//
// Detailed balance proof:
//   Pick a uniformly random ordered pair (i, j) with 0 <= i < j < N (prob = 1 / C(N,2)):
//   - Case A (Link removal): if L(i,j) == 1 (i.e. (i,j) is a Hasse link of C),
//       removing (i,j) from C gives C' = C \ {(i,j)} which is GUARANTEED transitively closed!
//   - Case B (Minimal link addition): if C(i,j) == 0, check if C' = C U {(i,j)} is ALREADY
//       transitively closed, which holds iff:
//         past(i) subset past(j)   AND   future(j) subset future(i)
//       If YES: (i,j) is a Hasse link in C', and Case A is its exact inverse move with identical
//       proposal probability 1 / C(N,2)!
//       If NO: reject (stay at C; self-loop preserves detailed balance identically).
//   - Case C (Non-link relation): if C(i,j) == 1 and L(i,j) == 0: reject (stay at C).
//
// Result: ZERO proposal asymmetry (q(C -> C') == q(C' -> C) identically!), exact ergodic
// sampling of exp(beta * Action(C)), and O(N/64) rejection of non-minimal pairs!
//
// Compile: g++ -O3 -march=native -fopenmp hasse_mc_detailed_balance.cpp -llapack -lblas -o hasse_mc_db
// Usage:   ./hasse_mc_db [N=120] [accepted_or_eval_budget=2500] [beta=300.0]

#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <random>
#include <string>
#include <vector>

extern "C" {
void dsyevd_(const char* jobz, const char* uplo, const int* n, double* a,
             const int* lda, double* w, double* work, const int* lwork,
             int* iwork, const int* liwork, int* info);
void dgemm_(const char* transa, const char* transb, const int* m, const int* n,
            const int* k, const double* alpha, const double* a, const int* lda,
            const double* b, const int* ldb, const double* beta, double* c,
            const int* ldc);
}

struct BitMatrix {
    int n;
    int words;
    std::vector<uint64_t> data;

    BitMatrix(int n_ = 0) : n(n_), words((n_ + 63) / 64), data(size_t(n_) * size_t((n_ + 63) / 64), 0ULL) {}
    inline void set(int i, int j) { data[size_t(i) * words + (j >> 6)] |= (1ULL << (j & 63)); }
    inline void clear(int i, int j) { data[size_t(i) * words + (j >> 6)] &= ~(1ULL << (j & 63)); }
    inline bool get(int i, int j) const { return (data[size_t(i) * words + (j >> 6)] >> (j & 63)) & 1ULL; }
    inline uint64_t* row(int i) { return &data[size_t(i) * words]; }
    inline const uint64_t* row(int i) const { return &data[size_t(i) * words]; }
    int popcount() const {
        int s = 0;
        for (uint64_t w : data) s += __builtin_popcountll(w);
        return s;
    }
    bool operator==(const BitMatrix& o) const { return n == o.n && data == o.data; }
};

static BitMatrix transitive_closure(const BitMatrix& A) {
    int n = A.n, W = A.words;
    BitMatrix C = A;
    for (int i = n - 2; i >= 0; --i) {
        uint64_t* ri = C.row(i);
        for (int w = (i >> 6); w < W; ++w) {
            uint64_t bits = ri[w];
            if (w == (i >> 6)) bits &= (~0ULL << ((i & 63) + 1));
            while (bits) {
                int b = __builtin_ctzll(bits);
                int j = (w << 6) + b;
                bits &= (bits - 1);
                const uint64_t* rj = C.row(j);
                for (int w2 = w; w2 < W; ++w2) ri[w2] |= rj[w2];
            }
        }
    }
    return C;
}

static BitMatrix hasse_from_tc(const BitMatrix& C) {
    int n = C.n, W = C.words;
    BitMatrix L = C;
    for (int i = 0; i < n - 1; ++i) {
        const uint64_t* ci = C.row(i);
        uint64_t* li = L.row(i);
        for (int w = (i >> 6); w < W; ++w) {
            uint64_t bits = ci[w];
            while (bits) {
                int b = __builtin_ctzll(bits);
                int k = (w << 6) + b;
                bits &= (bits - 1);
                const uint64_t* ck = C.row(k);
                for (int w2 = w; w2 < W; ++w2) li[w2] &= ~ck[w2];
            }
        }
    }
    return L;
}

static BitMatrix transpose_bits(const BitMatrix& C) {
    int n = C.n, W = C.words;
    BitMatrix CT(n);
    for (int i = 0; i < n; ++i) {
        const uint64_t* ci = C.row(i);
        for (int w = (i >> 6); w < W; ++w) {
            uint64_t bits = ci[w];
            while (bits) {
                int b = __builtin_ctzll(bits);
                int j = (w << 6) + b;
                bits &= (bits - 1);
                CT.set(j, i);
            }
        }
    }
    return CT;
}

// Check in O(N/64) if adding (i, j) (currently C(i,j)=0) keeps C transitively closed:
// past(i) subset past(j)  AND  future(j) subset future(i)
static inline bool is_valid_single_link_add(const BitMatrix& C, const BitMatrix& CT, int i, int j) {
    int W = C.words;
    const uint64_t* p_i = CT.row(i);
    const uint64_t* p_j = CT.row(j);
    for (int w = 0; w <= (i >> 6); ++w) {
        if (p_i[w] & ~p_j[w]) return false;
    }
    const uint64_t* f_j = C.row(j);
    const uint64_t* f_i = C.row(i);
    for (int w = (j >> 6); w < W; ++w) {
        if (f_j[w] & ~f_i[w]) return false;
    }
    return true;
}

static bool is_weakly_connected(const BitMatrix& L) {
    int n = L.n, W = L.words;
    std::vector<std::vector<int>> adj(n);
    for (int i = 0; i < n; ++i) {
        const uint64_t* li = L.row(i);
        for (int w = (i >> 6); w < W; ++w) {
            uint64_t bits = li[w];
            while (bits) {
                int b = __builtin_ctzll(bits);
                int j = (w << 6) + b;
                bits &= (bits - 1);
                adj[i].push_back(j);
                adj[j].push_back(i);
            }
        }
    }
    std::vector<char> vis(n, 0);
    std::vector<int> q;
    q.reserve(n);
    vis[0] = 1;
    q.push_back(0);
    for (size_t idx = 0; idx < q.size(); ++idx) {
        int u = q[idx];
        for (int v : adj[u]) {
            if (!vis[v]) {
                vis[v] = 1;
                q.push_back(v);
            }
        }
    }
    return int(q.size()) == n;
}

static double mm_dim_exact(double R) {
    if (R >= 0.999) return 1.0;
    if (R <= 1e-6) return 12.0;
    auto f = [](double d) {
        return std::exp(std::lgamma(d + 1.0) + std::lgamma(0.5 * d) - std::log(2.0) - std::lgamma(1.5 * d));
    };
    double lo = 1.0, hi = 12.0;
    for (int it = 0; it < 50; ++it) {
        double mid = 0.5 * (lo + hi);
        if (f(mid) > R) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}

struct Metrics {
    double a_31d;
    double a_bd_sj;
    double s_bd_norm;
    double d_mm;
    double r_ord;
    double bal;
    double lmax;
    double pr;
    double mean_k;
    int height;
};

struct Workspace {
    int n;
    std::vector<double> G, K, Kent, M, Delta, evals, work;
    std::vector<int> iwork, depth;
    int lwork, liwork;

    explicit Workspace(int n_)
        : n(n_), G(size_t(n_) * n_), K(size_t(n_) * n_), Kent(size_t(n_) * n_),
          M(size_t(n_) * n_), Delta(size_t(n_) * n_), evals(n_), depth(size_t(n_) * n_) {
        lwork = 1 + 6 * n + 2 * n * n;
        liwork = 3 + 5 * n;
        work.resize(lwork);
        iwork.resize(liwork);
    }
};

static Metrics eval_fast(const BitMatrix& L, const BitMatrix& C, const BitMatrix& CT, Workspace& ws,
                         double z = 0.75, double gamma = 0.08, double c_gate = 1.5) {
    int n = L.n, W = L.words;
    std::vector<int> k_out(n, 0), k_in(n, 0);
    std::vector<std::vector<int>> out_nbrs(n);
    int nL = 0;
    for (int i = 0; i < n; ++i) {
        const uint64_t* li = L.row(i);
        for (int w = (i >> 6); w < W; ++w) {
            uint64_t bits = li[w];
            while (bits) {
                int b = __builtin_ctzll(bits);
                int j = (w << 6) + b;
                bits &= (bits - 1);
                k_out[i]++;
                k_in[j]++;
                out_nbrs[i].push_back(j);
                nL++;
            }
        }
    }
    int nC = C.popcount();
    double r_ord = double(nC) / std::max(0.5 * n * (n - 1), 1.0);

    std::fill(ws.depth.begin(), ws.depth.end(), 0);
    int max_h = 0;
    for (int i = n - 2; i >= 0; --i) {
        int* di = &ws.depth[size_t(i) * n];
        for (int u : out_nbrs[i]) {
            if (1 > di[u]) di[u] = 1;
            const int* du = &ws.depth[size_t(u) * n];
            const uint64_t* cu = C.row(u);
            for (int w = (u >> 6); w < W; ++w) {
                uint64_t bits = cu[w];
                while (bits) {
                    int b = __builtin_ctzll(bits);
                    int j = (w << 6) + b;
                    bits &= (bits - 1);
                    int cand = du[j] + 1;
                    if (cand > di[j]) {
                        di[j] = cand;
                        if (cand > max_h) max_h = cand;
                    }
                }
            }
        }
    }
    if (nL > 0 && max_h == 0) max_h = 1;

    std::vector<double> inv_out(n, 0.0), inv_in(n, 0.0);
    for (int i = 0; i < n; ++i) {
        if (k_out[i] > 0) inv_out[i] = 1.0 / std::sqrt(double(k_out[i]));
        if (k_in[i] > 0) inv_in[i] = 1.0 / std::sqrt(double(k_in[i]));
    }
    std::fill(ws.G.begin(), ws.G.end(), 0.0);
    for (int i = n - 1; i >= 0; --i) {
        double* gi = &ws.G[size_t(i) * n];
        gi[i] = 1.0;
        for (int u : out_nbrs[i]) {
            double w_edge = z * inv_out[i] * inv_in[u];
            const double* gu = &ws.G[size_t(u) * n];
            gi[u] += w_edge;
            const uint64_t* cu = C.row(u);
            for (int wd = (u >> 6); wd < W; ++wd) {
                uint64_t bits = cu[wd];
                while (bits) {
                    int b = __builtin_ctzll(bits);
                    int j = (wd << 6) + b;
                    bits &= (bits - 1);
                    gi[j] += w_edge * gu[j];
                }
            }
        }
    }

    std::fill(ws.Kent.begin(), ws.Kent.end(), 0.0);
    double sum_h_deep = 0.0;
    int cnt_deep = 0;
    int N1 = 0, N2 = 0, N3 = 0;
    const double inv_ln2 = 1.0 / std::log(2.0);
    for (int i = 0; i < n - 2; ++i) {
        const double* gi = &ws.G[size_t(i) * n];
        const int* di = &ws.depth[size_t(i) * n];
        double* kei = &ws.Kent[size_t(i) * n];
        const uint64_t* ci = C.row(i);
        const uint64_t* li = L.row(i);
        for (int wd = (i >> 6); wd < W; ++wd) {
            uint64_t nonlink = ci[wd] & (~li[wd]);
            while (nonlink) {
                int b = __builtin_ctzll(nonlink);
                int j = (wd << 6) + b;
                nonlink &= (nonlink - 1);
                int dij = di[j];
                if (dij < 2) continue;
                const uint64_t* ctj = CT.row(j);
                int k_int = 0;
                double fsum = 0.0, f_log_f = 0.0;
                int w_lo = (i >> 6), w_hi = (j >> 6);
                for (int w2 = w_lo; w2 <= w_hi; ++w2) {
                    uint64_t inter = ci[w2] & ctj[w2];
                    if (!inter) continue;
                    k_int += __builtin_popcountll(inter);
                    while (inter) {
                        int b2 = __builtin_ctzll(inter);
                        int v = (w2 << 6) + b2;
                        inter &= (inter - 1);
                        double f = gi[v] * ws.G[size_t(v) * n + j];
                        if (f > 1e-18) {
                            fsum += f;
                            f_log_f += f * std::log(f);
                        }
                    }
                }
                if (k_int == 1) N1++;
                else if (k_int == 2) N2++;
                else if (k_int == 3) N3++;

                double kres = gi[j];
                if (kres <= 1e-15 || fsum <= 1e-18) continue;
                double h_int = (std::log(fsum) - f_log_f / fsum) * inv_ln2;
                double h_sp = std::max(0.0, h_int - std::log2(double(dij - 1)));
                kei[j] = kres * h_sp;
                if (dij >= 3) {
                    sum_h_deep += h_sp;
                    cnt_deep++;
                }
            }
        }
    }
    double mean_h_deep = cnt_deep > 0 ? (sum_h_deep / cnt_deep) : 0.0;
    double s_bd_norm = (4.0 / std::sqrt(6.0)) * (double(n) - double(nL) + 9.0 * N1 - 16.0 * N2 + 8.0 * N3) / double(n);

    double alpha_one = 1.0, beta_zero = 0.0;
    char trN = 'N', trT = 'T';
    dgemm_(&trN, &trT, &n, &n, &n, &alpha_one, ws.Kent.data(), &n, ws.Kent.data(), &n, &beta_zero, ws.M.data(), &n);
    char jobz = 'N', uplo = 'U';
    int info = 0;
    dsyevd_(&jobz, &uplo, &n, ws.M.data(), &n, ws.evals.data(), ws.work.data(), &ws.lwork, ws.iwork.data(), &ws.liwork, &info);
    double rc_ent = 0.0;
    for (int i = 0; i < n; ++i) {
        if (ws.evals[i] > 1e-15) rc_ent += std::log2(1.0 + ws.evals[i]);
    }
    double rcd_ent = 1000.0 * rc_ent / double(n + nL);
    double bal = rcd_ent * mean_h_deep;

    std::fill(ws.K.begin(), ws.K.end(), 0.0);
    for (int i = n - 1; i >= 0; --i) {
        double* ki = &ws.K[size_t(i) * n];
        for (int u : out_nbrs[i]) {
            ki[u] += 1.0;
            const double* ku = &ws.K[size_t(u) * n];
            const uint64_t* cu = C.row(u);
            for (int wd = (u >> 6); wd < W; ++wd) {
                uint64_t bits = cu[wd];
                while (bits) {
                    int b = __builtin_ctzll(bits);
                    int j = (wd << 6) + b;
                    bits &= (bits - 1);
                    ki[j] -= gamma * ku[j];
                }
            }
        }
    }
    std::fill(ws.Delta.begin(), ws.Delta.end(), 0.0);
    for (int i = 0; i < n; ++i) {
        const uint64_t* ci = C.row(i);
        for (int wd = (i >> 6); wd < W; ++wd) {
            uint64_t bits = ci[wd];
            while (bits) {
                int b = __builtin_ctzll(bits);
                int j = (wd << 6) + b;
                bits &= (bits - 1);
                double v = ws.K[size_t(i) * n + j];
                ws.Delta[size_t(i) * n + j] = v;
                ws.Delta[size_t(j) * n + i] = -v;
            }
        }
    }
    dgemm_(&trN, &trT, &n, &n, &n, &alpha_one, ws.Delta.data(), &n, ws.Delta.data(), &n, &beta_zero, ws.M.data(), &n);
    dsyevd_(&jobz, &uplo, &n, ws.M.data(), &n, ws.evals.data(), ws.work.data(), &ws.lwork, ws.iwork.data(), &ws.liwork, &info);
    double tr_w = 0.0, sum_sq = 0.0, lmax = 0.0;
    for (int i = 0; i < n; ++i) {
        if (ws.evals[i] > 1e-18) {
            double lam = std::sqrt(ws.evals[i]);
            tr_w += 0.5 * lam;
            sum_sq += 0.5 * ws.evals[i];
            if (lam > lmax) lmax = lam;
        }
    }
    double pr = sum_sq > 1e-18 ? (tr_w * tr_w) / (sum_sq * double(n)) : 0.0;
    double gate = std::tanh(c_gate * bal);
    double a_31d = gate * lmax * std::pow(pr, 1.5) * (1.0 - r_ord) * (1.0 - r_ord);
    double a_bd_sj = a_31d - 0.05 * std::abs(s_bd_norm);

    return {a_31d, a_bd_sj, s_bd_norm, mm_dim_exact(r_ord), r_ord, bal, lmax, pr, double(nL) / n, max_h + 1};
}

static BitMatrix connected_minkowski(int n, int dim, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> uni(-1.0, 1.0);
    std::vector<std::vector<double>> pts;
    pts.reserve(n);
    std::vector<double> bot(dim, 0.0); bot[0] = -1.0; pts.push_back(bot);
    while (int(pts.size()) < n - 1) {
        double t = uni(rng);
        double r2 = 0.0;
        std::vector<double> p(dim);
        p[0] = t;
        for (int d = 1; d < dim; ++d) {
            p[d] = uni(rng);
            r2 += p[d] * p[d];
        }
        if (std::abs(t) + std::sqrt(r2) <= 1.0) pts.push_back(p);
    }
    std::vector<double> top(dim, 0.0); top[0] = 1.0; pts.push_back(top);
    std::sort(pts.begin(), pts.end(), [](const auto& a, const auto& b) { return a[0] < b[0]; });
    BitMatrix C(n);
    for (int i = 0; i < n - 1; ++i) {
        for (int j = i + 1; j < n; ++j) {
            double dt = pts[j][0] - pts[i][0];
            double dr2 = 0.0;
            for (int d = 1; d < dim; ++d) {
                double dx = pts[j][d] - pts[i][d];
                dr2 += dx * dx;
            }
            if (dt > 0.0 && dt * dt >= dr2) C.set(i, j);
        }
    }
    return C;
}

static BitMatrix build_kr_k(int n, int k, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::vector<int> layer(n);
    if (k == 3) {
        int n1 = n / 4, n2 = n / 2;
        for (int i = 0; i < n; ++i) layer[i] = (i < n1) ? 0 : ((i < n1 + n2) ? 1 : 2);
    } else {
        for (int i = 0; i < n; ++i) layer[i] = int(double(i) * k / n);
    }
    BitMatrix C(n);
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (layer[j] == layer[i] + 1 && u01(rng) < 0.5) C.set(i, j);
        }
    }
    return transitive_closure(C);
}

int main(int argc, char** argv) {
    int N_mc = (argc > 1) ? std::atoi(argv[1]) : 120;
    int eval_budget = (argc > 2) ? std::atoi(argv[2]) : 2500; // number of VALID single-link move evaluations
    double beta = (argc > 3) ? std::atof(argv[3]) : 600.0;
    int use_bd = (argc > 4) ? std::atoi(argv[4]) : 0; // 0 = A_31D, 1 = A_BD+SJ

    auto t0 = std::chrono::steady_clock::now();
    std::printf("=== EXACT DETAILED-BALANCE SINGLE-LINK HASSE MC (N=%d, valid_evals=%d, beta=%.0f, action=%s) ===\n",
                N_mc, eval_budget, beta, use_bd ? "A_BD+SJ" : "A_31D");

    // 0. Sanity-check exact detailed-balance move logic on a 3+1D poset!
    {
        BitMatrix C0 = connected_minkowski(40, 4, 1);
        BitMatrix L0 = hasse_from_tc(C0);
        BitMatrix CT0 = transpose_bits(C0);
        int n_add = 0, n_rem = 0;
        for (int i = 0; i < 40; ++i) {
            for (int j = i + 1; j < 40; ++j) {
                if (L0.get(i, j)) {
                    BitMatrix Ct = C0; Ct.clear(i, j);
                    assert(transitive_closure(Ct) == Ct);
                    // Verify reverse move is a valid single-link add!
                    BitMatrix CTt = transpose_bits(Ct);
                    assert(is_valid_single_link_add(Ct, CTt, i, j));
                    n_rem++;
                } else if (!C0.get(i, j) && is_valid_single_link_add(C0, CT0, i, j)) {
                    BitMatrix Ct = C0; Ct.set(i, j);
                    assert(transitive_closure(Ct) == Ct);
                    BitMatrix Lt = hasse_from_tc(Ct);
                    assert(Lt.get(i, j)); // exact reverse move!
                    n_add++;
                }
            }
        }
        std::printf("  Detailed-balance unit test PASSED (N=40 3+1D: %d reversible add moves, %d reversible remove moves).\n\n",
                    n_add, n_rem);
    }

    struct Init { std::string name; BitMatrix C; };
    std::vector<Init> inits = {
        {"3+1D Mink", connected_minkowski(N_mc, 4, 7)},
        {"2+1D Mink", connected_minkowski(N_mc, 3, 7)},
        {"4+1D Mink", connected_minkowski(N_mc, 5, 7)},
        {"KR-3",      build_kr_k(N_mc, 3, 7)},
        {"KR-4",      build_kr_k(N_mc, 4, 7)},
    };

    std::vector<std::string> logs(inits.size());
    int cp = std::max(1, eval_budget / 5);

    #pragma omp parallel for schedule(dynamic)
    for (int idx = 0; idx < int(inits.size()); ++idx) {
        Workspace ws_t(N_mc);
        std::mt19937_64 rng(2026 + idx * 41);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        BitMatrix C = inits[idx].C;
        BitMatrix L = hasse_from_tc(C);
        BitMatrix CT = transpose_bits(C);
        Metrics m = eval_fast(L, C, CT, ws_t);

        std::string log;
        char buf[256];
        auto get_act = [&](const Metrics& x) { return use_bd ? x.a_bd_sj : x.a_31d; };
        std::snprintf(buf, sizeof(buf),
                      "  [%s] eval=   0: d_MM=%5.2f h=%2d <k>=%5.2f Bal=%5.2f S_BD=%6.1f A_31D=%7.4f Act=%7.4f\n",
                      inits[idx].name.c_str(), m.d_mm, m.height, m.mean_k, m.bal, m.s_bd_norm, m.a_31d, get_act(m));
        log += buf;

        int evals = 0, acc_add = 0, acc_rem = 0;
        long long raw_props = 0;
        // Safety cap on raw proposals in case poset has very few valid single-link moves
        long long max_raw = 2000000LL;
        while (evals < eval_budget && raw_props < max_raw) {
            raw_props++;
            int i = int(rng() % (N_mc - 1));
            int j = i + 1 + int(rng() % (N_mc - 1 - i));
            bool is_rem = L.get(i, j);
            bool is_add = (!is_rem) && (!C.get(i, j)) && is_valid_single_link_add(C, CT, i, j);
            if (!is_rem && !is_add) continue; // exact self-loop!

            BitMatrix Ct = C;
            BitMatrix CTt = CT;
            if (is_rem) {
                Ct.clear(i, j);
                CTt.clear(j, i);
            } else {
                Ct.set(i, j);
                CTt.set(j, i);
            }
            BitMatrix Lt = hasse_from_tc(Ct);
            if (!is_weakly_connected(Lt)) continue; // symmetric connectivity constraint (detailed balance preserved!)

            evals++;
            Metrics mn = eval_fast(Lt, Ct, CTt, ws_t);
            double dS = beta * (get_act(mn) - get_act(m));
            if (dS >= 0.0 || u01(rng) < std::exp(std::max(dS, -50.0))) {
                C = std::move(Ct);
                CT = std::move(CTt);
                L = std::move(Lt);
                m = mn;
                if (is_add) acc_add++;
                else acc_rem++;
            }
            if (evals % cp == 0) {
                std::snprintf(buf, sizeof(buf),
                              "  [%s] eval=%4d (+%3d/-%3d): d_MM=%5.2f h=%2d <k>=%5.2f Bal=%5.2f S_BD=%6.1f A_31D=%7.4f Act=%7.4f\n",
                              inits[idx].name.c_str(), evals, acc_add, acc_rem,
                              m.d_mm, m.height, m.mean_k, m.bal, m.s_bd_norm, m.a_31d, get_act(m));
                log += buf;
            }
        }
        logs[idx] = log + "\n";
    }
    for (const auto& s : logs) std::printf("%s", s.c_str());

    auto t1 = std::chrono::steady_clock::now();
    std::printf("Elapsed: %.2f s\n", std::chrono::duration<double>(t1 - t0).count());
    return 0;
}
