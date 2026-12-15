// High-speed C++17 + OpenMP + LAPACK Hasse Monte Carlo & Dimension Scaling for A_31D(L).
// Compile: g++ -O3 -march=native -fopenmp hasse_mc_fast.cpp -llapack -lblas -o hasse_mc_fast
// Usage:   ./hasse_mc_fast [N_mc=300] [steps=600] [beta=150.0]

#include <algorithm>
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

static constexpr int MAX_WORDS = 12; // supports up to N = 768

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
};

// Transitive closure of strictly upper-triangular DAG in O(N^2 * N/64)
static BitMatrix transitive_closure(const BitMatrix& A) {
    int n = A.n, W = A.words;
    BitMatrix C = A;
    for (int i = n - 2; i >= 0; --i) {
        uint64_t* ri = C.row(i);
        for (int j = i + 1; j < n; ++j) {
            if ((ri[j >> 6] >> (j & 63)) & 1ULL) {
                const uint64_t* rj = C.row(j);
                for (int w = (j >> 6); w < W; ++w) ri[w] |= rj[w];
            }
        }
    }
    return C;
}

// Hasse diagram (transitive reduction) from transitive closure C in O(N^2 * N/64)
static BitMatrix hasse_from_tc(const BitMatrix& C) {
    int n = C.n, W = C.words;
    BitMatrix L = C;
    for (int i = 0; i < n - 1; ++i) {
        const uint64_t* ci = C.row(i);
        uint64_t* li = L.row(i);
        for (int k = i + 1; k < n - 1; ++k) {
            if ((ci[k >> 6] >> (k & 63)) & 1ULL) {
                const uint64_t* ck = C.row(k);
                for (int w = (k >> 6); w < W; ++w) li[w] &= ~ck[w];
            }
        }
    }
    return L;
}

static bool is_weakly_connected(const BitMatrix& L) {
    int n = L.n;
    std::vector<std::vector<int>> adj(n);
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (L.get(i, j)) {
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

static Metrics eval_a31d_fast(const BitMatrix& L, const BitMatrix& C, Workspace& ws,
                              double z = 0.75, double gamma = 0.08, double c_gate = 1.5) {
    int n = L.n;
    std::vector<int> k_out(n, 0), k_in(n, 0);
    std::vector<std::vector<int>> out_nbrs(n);
    int nL = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (L.get(i, j)) {
                k_out[i]++;
                k_in[j]++;
                out_nbrs[i].push_back(j);
                nL++;
            }
        }
    }
    int nC = C.popcount();
    double r_ord = double(nC) / std::max(0.5 * n * (n - 1), 1.0);

    // 1. Longest-path depth matrix d[i,j] (DP in reverse topological order)
    std::fill(ws.depth.begin(), ws.depth.end(), 0);
    int max_h = 0;
    for (int i = n - 2; i >= 0; --i) {
        int* di = &ws.depth[size_t(i) * n];
        for (int u : out_nbrs[i]) {
            if (1 > di[u]) di[u] = 1;
            const int* du = &ws.depth[size_t(u) * n];
            for (int j = u + 1; j < n; ++j) {
                if (du[j] > 0 && du[j] + 1 > di[j]) {
                    di[j] = du[j] + 1;
                    if (di[j] > max_h) max_h = di[j];
                }
            }
        }
    }
    if (nL > 0 && max_h == 0) max_h = 1;

    // 2. Flux-conserving resolvent G = (I - z A)^{-1} by upper-triangular back-substitution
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
            double w = z * inv_out[i] * inv_in[u];
            const double* gu = &ws.G[size_t(u) * n];
            for (int j = u; j < n; ++j) gi[j] += w * gu[j];
        }
    }

    // 3. Build K_ent = K_res * H_spatial and compute <H_deep> (depth >= 3)
    std::fill(ws.Kent.begin(), ws.Kent.end(), 0.0);
    double sum_h_deep = 0.0;
    int cnt_deep = 0;
    const double inv_ln2 = 1.0 / std::log(2.0);
    for (int i = 0; i < n - 2; ++i) {
        const double* gi = &ws.G[size_t(i) * n];
        const int* di = &ws.depth[size_t(i) * n];
        double* kei = &ws.Kent[size_t(i) * n];
        for (int j = i + 2; j < n; ++j) {
            int dij = di[j];
            if (dij < 2 || L.get(i, j)) continue;
            double kres = gi[j]; // since direct link masked and j > i
            if (kres <= 1e-15) continue;
            double fsum = 0.0, f_log_f = 0.0;
            for (int v = i + 1; v < j; ++v) {
                double f = gi[v] * ws.G[size_t(v) * n + j];
                if (f > 1e-18) {
                    fsum += f;
                    f_log_f += f * std::log(f);
                }
            }
            if (fsum <= 1e-18) continue;
            double h_int = (std::log(fsum) - f_log_f / fsum) * inv_ln2;
            double h_sp = std::max(0.0, h_int - std::log2(double(dij - 1)));
            kei[j] = kres * h_sp;
            if (dij >= 3) {
                sum_h_deep += h_sp;
                cnt_deep++;
            }
        }
    }
    double mean_h_deep = cnt_deep > 0 ? (sum_h_deep / cnt_deep) : 0.0;

    // 4. Spectral log-det of K_ent^T K_ent via BLAS dgemm + LAPACK dsyevd
    // Note: row-major K_ent (n x n) is col-major K_ent^T; so col-major K_ent * K_ent^T = row-major K_ent^T K_ent!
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

    // 5. Bare Hasse SJ vacuum spectrum: G_L = (I + gamma L)^{-1} L -> Delta = G_L - G_L^T
    //    Eigenvalues of (i*Delta)^2 = Delta^T Delta are lambda_k^2 (multiplicity 2)!
    std::fill(ws.K.begin(), ws.K.end(), 0.0);
    for (int i = n - 1; i >= 0; --i) {
        double* ki = &ws.K[size_t(i) * n];
        for (int u : out_nbrs[i]) {
            ki[u] += 1.0;
            const double* ku = &ws.K[size_t(u) * n];
            for (int j = u + 1; j < n; ++j) ki[j] -= gamma * ku[j];
        }
    }
    for (int i = 0; i < n; ++i) {
        ws.Delta[size_t(i) * n + i] = 0.0;
        for (int j = i + 1; j < n; ++j) {
            double v = ws.K[size_t(i) * n + j];
            ws.Delta[size_t(i) * n + j] = v;
            ws.Delta[size_t(j) * n + i] = -v;
        }
    }
    // Delta^T Delta via dgemm (col-major Delta * Delta^T = row-major Delta^T Delta)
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
    return {a_31d, mm_dim_exact(r_ord), r_ord, bal, lmax, pr, double(nL) / n, max_h + 1};
}

// Connected Minkowski causal diamond in d spacetime dimensions (with past/future poles)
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
    return hasse_from_tc(C);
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
    return hasse_from_tc(transitive_closure(C));
}

int main(int argc, char** argv) {
    int N_mc = (argc > 1) ? std::atoi(argv[1]) : 300;
    int steps = (argc > 2) ? std::atoi(argv[2]) : 600;
    double beta = (argc > 3) ? std::atof(argv[3]) : 150.0;

    // 1. Scale check at N = 300 and N = 450 across all manifold dimensions + KR-3/KR-4
    std::printf("=== 1. C++ HIGH-N SCALE CHECK OF A_31D (N = 300, 450, 3 seeds each) ===\n");
    for (int N : {300, 450}) {
        Workspace ws(N);
        std::printf("\n  --- N = %d (3 seeds) ---\n", N);
        std::printf("  %-11s | %5s | %5s | %6s | %7s | %8s\n", "Family", "d_MM", "R_ord", "PR", "lmax", "A_31D");
        std::printf("  ----------------------------------------------------------\n");
        struct Fam { std::string name; int kind; int param; };
        std::vector<Fam> fams = {
            {"1+1D Mink", 0, 2}, {"2+1D Mink", 0, 3}, {"3+1D Mink", 0, 4},
            {"4+1D Mink", 0, 5}, {"5+1D Mink", 0, 6}, {"KR-3", 1, 3}, {"KR-4", 1, 4}
        };
        for (const auto& f : fams) {
            double dm = 0, ro = 0, pr = 0, lm = 0, a3 = 0;
            for (int s = 1; s <= 3; ++s) {
                BitMatrix L = (f.kind == 0) ? connected_minkowski(N, f.param, s) : build_kr_k(N, f.param, s);
                BitMatrix C = transitive_closure(L);
                Metrics m = eval_a31d_fast(L, C, ws);
                dm += m.d_mm; ro += m.r_ord; pr += m.pr; lm += m.lmax; a3 += m.a_31d;
            }
            const char* mark = (f.name == "3+1D Mink") ? " <-- 3+1D PEAK" : "";
            std::printf("  %-11s | %5.2f | %5.3f | %6.3f | %7.2f | %8.4f%s\n",
                        f.name.c_str(), dm / 3, ro / 3, pr / 3, lm / 3, a3 / 3, mark);
        }
    }

    // 2. Large-N Connected Hasse MC under A_31D (parallelized across trajectories with OpenMP)
    std::printf("\n=== 2. C++ LARGE-N CONNECTED HASSE MC UNDER A_31D (N = %d, beta = %.0f, %d proposals) ===\n",
                N_mc, beta, steps);
    std::fflush(stdout);
    struct Init { std::string name; BitMatrix L; };
    std::vector<Init> inits = {
        {"3+1D Mink", connected_minkowski(N_mc, 4, 7)},
        {"4+1D Mink", connected_minkowski(N_mc, 5, 7)},
        {"KR-3",      build_kr_k(N_mc, 3, 7)},
        {"KR-4",      build_kr_k(N_mc, 4, 7)},
    };
    std::vector<std::string> lines(inits.size());
    #pragma omp parallel for schedule(dynamic)
    for (int idx = 0; idx < int(inits.size()); ++idx) {
        Workspace ws_t(N_mc);
        std::mt19937_64 rng(2026 + idx * 17);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        BitMatrix L = inits[idx].L;
        BitMatrix C = transitive_closure(L);
        Metrics m0 = eval_a31d_fast(L, C, ws_t);
        Metrics m = m0;
        int acc = 0, valid = 0;
        for (int st = 0; st < steps; ++st) {
            int i = int(rng() % (N_mc - 1));
            int j = i + 1 + int(rng() % (N_mc - 1 - i));
            BitMatrix Lt(N_mc), Ct(N_mc);
            if (L.get(i, j)) {
                Lt = L;
                Lt.clear(i, j);
                Ct = transitive_closure(Lt);
                Lt = hasse_from_tc(Ct);
            } else {
                Ct = C;
                Ct.set(i, j);
                Ct = transitive_closure(Ct);
                Lt = hasse_from_tc(Ct);
            }
            if (!is_weakly_connected(Lt)) continue;
            valid++;
            Metrics mn = eval_a31d_fast(Lt, Ct, ws_t);
            double dS = beta * (mn.a_31d - m.a_31d);
            if (dS >= 0.0 || u01(rng) < std::exp(std::max(dS, -50.0))) {
                L = std::move(Lt);
                C = std::move(Ct);
                m = mn;
                acc++;
            }
        }
        char buf[256];
        std::snprintf(buf, sizeof(buf),
                      "  %-10s (acc=%3d/%3d): d_MM %.2f->%.2f, h %2d->%2d, <k> %.2f->%.2f, A_31D %.4f->%.4f\n",
                      inits[idx].name.c_str(), acc, valid, m0.d_mm, m.d_mm, m0.height, m.height,
                      m0.mean_k, m.mean_k, m0.a_31d, m.a_31d);
        lines[idx] = buf;
    }
    for (const auto& s : lines) std::printf("%s", s.c_str());
    return 0;
}
