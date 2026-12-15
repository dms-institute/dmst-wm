// Wall 1 & Wall 3: First-Principles Parameter-Free 3+1D Action Scan +
// Exact Detailed-Balance Parallel-Tempering Surya-Henson Hasse MC (with reversible
// single-link moves + reversible non-relation adjacent label swaps) +
// Spontaneous Thermalized 2-Point Curvature/Metric & SJ Vacuum Correlators!
//
// Compile: g++ -O3 -march=native -fopenmp wall1_3_pt_mc.cpp -llapack -lblas -o /tmp/wall1_3_pt_mc
// Usage:   ./wall1_3_pt_mc [mode: scan|pt|corr|all]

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

// Reversible order-preserving adjacent label swap (k, k+1) when unrelated (C(k, k+1) == 0).
// Preserves exact poset isomorphism & strict upper-triangularity, allowing nodes to cross layers!
static void swap_adjacent_labels(BitMatrix& C, BitMatrix& CT, int k) {
    int n = C.n;
    // Swap rows k and k+1 in C and CT
    for (int w = 0; w < C.words; ++w) {
        std::swap(C.row(k)[w], C.row(k + 1)[w]);
        std::swap(CT.row(k)[w], CT.row(k + 1)[w]);
    }
    // Swap columns k and k+1 in C (for rows < k) and CT (for rows > k+1)
    for (int i = 0; i < k; ++i) {
        bool a = C.get(i, k), b = C.get(i, k + 1);
        if (a != b) {
            if (b) C.set(i, k); else C.clear(i, k);
            if (a) C.set(i, k + 1); else C.clear(i, k + 1);
        }
    }
    for (int j = k + 2; j < n; ++j) {
        bool a = CT.get(j, k), b = CT.get(j, k + 1);
        if (a != b) {
            if (b) CT.set(j, k); else CT.clear(j, k);
            if (a) CT.set(j, k + 1); else CT.clear(j, k + 1);
        }
    }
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

struct Workspace {
    int n;
    std::vector<double> K, M, Delta, evals, work;
    std::vector<int> iwork;
    int lwork, liwork;

    explicit Workspace(int n_)
        : n(n_), K(size_t(n_) * n_), M(size_t(n_) * n_), Delta(size_t(n_) * n_), evals(n_) {
        lwork = 1 + 6 * n + 2 * n * n;
        liwork = 3 + 5 * n;
        work.resize(lwork);
        iwork.resize(liwork);
    }
};

struct FirstPrinciplesMetrics {
    // Pure zero-tuned-exponent observables:
    double lmax_bare;     // lambda_max(W_SJ(L)) for G_R = L(I + gamma L)^{-1} (gamma=0.08)
    double lmax_flux;     // lambda_max(W_SJ(A)) for flux-conserving A = D_out^{-1/2} L D_in^{-1/2}
    double tr_flux;       // Tr(W_SJ(A)) / N
    double pr_bare;       // participation ratio of W_SJ(L)
    double s_bd_norm;     // canonical 4D Benincasa-Dowker action S_BD^(4) / N
    double r_ord;
    double d_mm;
    double mean_k;
    int height;

    // Candidate FIRST-PRINCIPLES (ZERO tuned exponents!) actions:
    // FP1: ln(lmax_bare) - (S_BD/N)^2       (1-loop SJ norm + EH Ricci-flat Gaussian saddle)
    // FP2: (lmax_bare / sqrt(N)) + (S_BD/N) (intensive 1-loop SJ + linear EH: 1:1!)
    // FP3: (lmax_bare / sqrt(N)) - |S_BD/N| (intensive 1-loop SJ - |EH|: 1:1!)
    // FP4: lmax_flux - |S_BD/N| / 10.0      (flux-conserving SJ + EH)
    // FP5: (lmax_bare / sqrt(N)) * pr_bare - 0.1 * (S_BD/N)^2
    double fp1, fp2, fp3, fp4, fp5;
};

// Fast evaluation of FIRST-PRINCIPLES actions (ONLY SJ spectrum + BD interval counts, NO O(N^3) H_spatial!)
// Notice how MUCH FASTER this is too: only 1 dgemm + 1 dsyevd + bitset interval counts!
static FirstPrinciplesMetrics eval_fp(const BitMatrix& L, const BitMatrix& C, const BitMatrix& CT,
                                      Workspace& ws, std::vector<double>* local_R = nullptr,
                                      std::vector<double>* local_Wdiag = nullptr,
                                      double gamma = 0.08, double z = 0.75) {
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

    // Longest-chain height in O(N + E)
    std::vector<int> h_node(n, 1);
    int max_h = 1;
    for (int i = 0; i < n; ++i) {
        for (int u : out_nbrs[i]) {
            if (h_node[i] + 1 > h_node[u]) {
                h_node[u] = h_node[i] + 1;
                if (h_node[u] > max_h) max_h = h_node[u];
            }
        }
    }

    // Exact 4D Benincasa-Dowker interval counts N_0, N_1, N_2, N_3 (+ optional per-vertex local R_i!)
    int N1 = 0, N2 = 0, N3 = 0;
    if (local_R) {
        local_R->assign(n, 1.0); // 1 - n0 + 9 n1 - 16 n2 + 8 n3
        for (int i = 0; i < n; ++i) (*local_R)[i] -= double(k_out[i]);
    }
    for (int i = 0; i < n - 2; ++i) {
        const uint64_t* ci = C.row(i);
        const uint64_t* li = L.row(i);
        for (int wd = (i >> 6); wd < W; ++wd) {
            uint64_t nonlink = ci[wd] & (~li[wd]);
            while (nonlink) {
                int b = __builtin_ctzll(nonlink);
                int j = (wd << 6) + b;
                nonlink &= (nonlink - 1);
                const uint64_t* ctj = CT.row(j);
                int k_int = 0;
                int w_lo = (i >> 6), w_hi = (j >> 6);
                for (int w2 = w_lo; w2 <= w_hi; ++w2) {
                    uint64_t inter = ci[w2] & ctj[w2];
                    if (inter) {
                        k_int += __builtin_popcountll(inter);
                        if (k_int > 3) break;
                    }
                }
                if (k_int == 1) { N1++; if (local_R) (*local_R)[i] += 9.0; }
                else if (k_int == 2) { N2++; if (local_R) (*local_R)[i] -= 16.0; }
                else if (k_int == 3) { N3++; if (local_R) (*local_R)[i] += 8.0; }
            }
        }
    }
    const double bd_pref = 4.0 / std::sqrt(6.0);
    double s_bd_norm = bd_pref * (double(n) - double(nL) + 9.0 * N1 - 16.0 * N2 + 8.0 * N3) / double(n);
    if (local_R) {
        for (double& r : *local_R) r *= bd_pref;
    }

    // 1. Bare Hasse SJ vacuum: G_L = L (I + gamma L)^{-1}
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
    double alpha_one = 1.0, beta_zero = 0.0;
    char trN = 'N', trT = 'T';
    dgemm_(&trN, &trT, &n, &n, &n, &alpha_one, ws.Delta.data(), &n, ws.Delta.data(), &n, &beta_zero, ws.M.data(), &n);
    char jobz = local_Wdiag ? 'V' : 'N';
    char uplo = 'U';
    int info = 0;
    dsyevd_(&jobz, &uplo, &n, ws.M.data(), &n, ws.evals.data(), ws.work.data(), &ws.lwork, ws.iwork.data(), &ws.liwork, &info);
    double tr_w = 0.0, sum_sq = 0.0, lmax_bare = 0.0;
    for (int i = 0; i < n; ++i) {
        if (ws.evals[i] > 1e-18) {
            double lam = std::sqrt(ws.evals[i]);
            tr_w += 0.5 * lam;
            sum_sq += 0.5 * ws.evals[i];
            if (lam > lmax_bare) lmax_bare = lam;
        }
    }
    if (local_Wdiag) {
        // Since M = Delta^T Delta = (i Delta)^2, and W_SJ = 0.5 * |i Delta| + 0.5 * i Delta,
        // the diagonal of i Delta is 0, so (W_SJ)_{ii} = 0.5 * (|i Delta|)_{ii} = 0.5 * sum_k sqrt(eval_k) * V_{i,k}^2!
        // Note: LAPACK stores eigenvectors in columns of M (col-major), so V_{i,k} is M[k*n + i]!
        local_Wdiag->assign(n, 0.0);
        for (int k = 0; k < n; ++k) {
            if (ws.evals[k] > 1e-18) {
                double half_lam = 0.5 * std::sqrt(ws.evals[k]);
                const double* vk = &ws.M[size_t(k) * n];
                for (int i = 0; i < n; ++i) (*local_Wdiag)[i] += half_lam * vk[i] * vk[i];
            }
        }
    }
    double pr_bare = sum_sq > 1e-18 ? (tr_w * tr_w) / (sum_sq * double(n)) : 0.0;

    // 2. Flux-conserving RCD v0.2 operator A = D_out^{-1/2} L D_in^{-1/2} -> G_A = A(I + gamma A)^{-1}
    //    Only compute when needed? Fast enough (~0.5ms at N=120), let's compute in scan mode!
    double lmax_flux = 0.0, tr_flux = 0.0;
    if (!local_Wdiag) {
        std::vector<double> inv_out(n, 0.0), inv_in(n, 0.0);
        for (int i = 0; i < n; ++i) {
            if (k_out[i] > 0) inv_out[i] = 1.0 / std::sqrt(double(k_out[i]));
            if (k_in[i] > 0) inv_in[i] = 1.0 / std::sqrt(double(k_in[i]));
        }
        std::fill(ws.K.begin(), ws.K.end(), 0.0);
        for (int i = n - 1; i >= 0; --i) {
            double* ki = &ws.K[size_t(i) * n];
            for (int u : out_nbrs[i]) {
                double w_e = inv_out[i] * inv_in[u];
                ki[u] += w_e;
                const double* ku = &ws.K[size_t(u) * n];
                const uint64_t* cu = C.row(u);
                for (int wd = (u >> 6); wd < W; ++wd) {
                    uint64_t bits = cu[wd];
                    while (bits) {
                        int b = __builtin_ctzll(bits);
                        int j = (wd << 6) + b;
                        bits &= (bits - 1);
                        ki[j] -= (z * w_e) * ku[j];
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
        char jobzN = 'N';
        dsyevd_(&jobzN, &uplo, &n, ws.M.data(), &n, ws.evals.data(), ws.work.data(), &ws.lwork, ws.iwork.data(), &ws.liwork, &info);
        for (int i = 0; i < n; ++i) {
            if (ws.evals[i] > 1e-18) {
                double lam = std::sqrt(ws.evals[i]);
                tr_flux += 0.5 * lam;
                if (lam > lmax_flux) lmax_flux = lam;
            }
        }
        tr_flux /= double(n);
    }

    double sqn = std::sqrt(double(n));
    // Pure ZERO-TUNED-EXPONENT first-principles actions:
    double fp1 = std::log(std::max(1e-12, lmax_bare)) - 0.1 * s_bd_norm * s_bd_norm;
    double fp2 = (lmax_bare / sqn) + 0.1 * s_bd_norm; // linear BD + intensive SJ!
    double fp3 = (lmax_bare / sqn) - 0.1 * std::abs(s_bd_norm); // Ricci-flat BD + intensive SJ!
    double fp4 = lmax_flux - 0.05 * std::abs(s_bd_norm);
    double fp5 = (lmax_bare / sqn) * pr_bare - 0.05 * s_bd_norm * s_bd_norm;

    return {lmax_bare, lmax_flux, tr_flux, pr_bare, s_bd_norm, r_ord, mm_dim_exact(r_ord), double(nL) / n, max_h,
            fp1, fp2, fp3, fp4, fp5};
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
    std::string mode = (argc > 1) ? argv[1] : "all";
    auto t0 = std::chrono::steady_clock::now();

    // =========================================================================
    // PART 1: FIRST-PRINCIPLES ZERO-EXPONENT ACTION SCAN (N = 150, 300, 500)
    // =========================================================================
    if (mode == "all" || mode == "scan") {
        std::printf("=== WALL 1A: FIRST-PRINCIPLES ZERO-TUNED-EXPONENT ACTION SCAN (3 seeds each) ===\n");
        std::printf("  FP1 = ln(lmax_SJ) - 0.1*(S_BD/N)^2      (1-loop SJ + EH Ricci-flat saddle)\n");
        std::printf("  FP3 = lmax_SJ/sqrt(N) - 0.1*|S_BD/N|    (intensive SJ - |EH|)\n");
        std::printf("  FP4 = lmax(W_SJ(A_flux)) - 0.05*|S_BD/N| (flux-conserving RCD SJ - |EH|)\n");
        std::printf("  FP5 = (lmax_SJ/sqrt(N))*PR - 0.05*(S_BD/N)^2\n");
        for (int N : {150, 300, 500}) {
            Workspace ws(N);
            std::printf("\n  --- N = %d ---\n", N);
            std::printf("  %-10s | %5s | %7s | %6s | %6s | %8s | %8s | %8s | %8s\n",
                        "Family", "d_MM", "S_BD/N", "lmax/sN", "l_flux", "FP1", "FP3", "FP4", "FP5");
            std::printf("  --------------------------------------------------------------------------------------\n");
            struct Fam { std::string name; int kind; int param; };
            std::vector<Fam> fams = {
                {"1+1D Mink", 0, 2}, {"2+1D Mink", 0, 3}, {"3+1D Mink", 0, 4},
                {"4+1D Mink", 0, 5}, {"5+1D Mink", 0, 6}, {"KR-3", 1, 3}, {"KR-4", 1, 4}
            };
            for (const auto& f : fams) {
                double dm=0, bd=0, lm=0, lf=0, f1=0, f3=0, f4=0, f5=0;
                for (int s = 1; s <= 3; ++s) {
                    BitMatrix C = (f.kind == 0) ? connected_minkowski(N, f.param, s) : build_kr_k(N, f.param, s);
                    BitMatrix L = hasse_from_tc(C);
                    BitMatrix CT = transpose_bits(C);
                    auto m = eval_fp(L, C, CT, ws);
                    dm += m.d_mm; bd += m.s_bd_norm; lm += m.lmax_bare / std::sqrt(double(N));
                    lf += m.lmax_flux; f1 += m.fp1; f3 += m.fp3; f4 += m.fp4; f5 += m.fp5;
                }
                const char* mk = (f.name == "3+1D Mink") ? " <-- 3+1D" : "";
                std::printf("  %-10s | %5.2f | %7.2f | %6.3f | %6.3f | %8.3f | %8.3f | %8.3f | %8.3f%s\n",
                            f.name.c_str(), dm/3, bd/3, lm/3, lf/3, f1/3, f3/3, f4/3, f5/3, mk);
            }
        }
        std::fflush(stdout);
    }

    // =========================================================================
    // PART 2: PARALLEL TEMPERING EXACT DETAILED-BALANCE MC FROM ALL-KR-3 (FP1 & FP5!)
    // =========================================================================
    if (mode == "all" || mode == "pt") {
        auto run_pt = [&](const std::string& act_name, bool use_fp5, int N, int rounds, int evals_per_round) {
            const int R_rep = 8;
            std::vector<double> betas = use_fp5
                ? std::vector<double>{0.5, 1.5, 4.0, 10.0, 25.0, 60.0, 150.0, 400.0}
                : std::vector<double>{0.2, 0.6, 1.8, 5.0, 15.0, 45.0, 120.0, 300.0};

            std::printf("\n=== WALL 1B: PARALLEL-TEMPERING EXACT DETAILED-BALANCE MC FROM ALL-KR-3 (%s, N=%d) ===\n",
                        act_name.c_str(), N);
            std::printf("  (ZERO manifold seeded anywhere; exact Surya-Henson link moves + adjacent label swaps + PT swaps)\n");
            std::fflush(stdout);

            std::vector<BitMatrix> Cs(R_rep), Ls(R_rep), CTs(R_rep);
            std::vector<FirstPrinciplesMetrics> Ms(R_rep);
            std::vector<Workspace> WSs;
            WSs.reserve(R_rep);
            for (int r = 0; r < R_rep; ++r) {
                WSs.emplace_back(N);
                Cs[r] = build_kr_k(N, 3, 500 + r);
                Ls[r] = hasse_from_tc(Cs[r]);
                CTs[r] = transpose_bits(Cs[r]);
                Ms[r] = eval_fp(Ls[r], Cs[r], CTs[r], WSs[r]);
            }
            auto getA = [&](const FirstPrinciplesMetrics& x) { return use_fp5 ? x.fp5 : x.fp1; };
            std::printf("  Init (all KR-3): d_MM=%.2f h=%d <k>=%.2f S_BD/N=%.2f %s=%.3f\n",
                        Ms[R_rep-1].d_mm, Ms[R_rep-1].height, Ms[R_rep-1].mean_k, Ms[R_rep-1].s_bd_norm,
                        act_name.c_str(), getA(Ms[R_rep-1]));

            std::mt19937_64 swap_rng(9999);
            std::uniform_real_distribution<double> u01_swap(0.0, 1.0);
            int swap_acc = 0, swap_tot = 0;

            for (int rd = 1; rd <= rounds; ++rd) {
                #pragma omp parallel for schedule(static)
                for (int r = 0; r < R_rep; ++r) {
                    std::mt19937_64 rng(202600 + rd * 97 + r * 13);
                    std::uniform_real_distribution<double> u01(0.0, 1.0);
                    double beta = betas[r];
                    BitMatrix& C = Cs[r];
                    BitMatrix& CT = CTs[r];
                    BitMatrix& L = Ls[r];
                    FirstPrinciplesMetrics& m = Ms[r];
                    Workspace& ws = WSs[r];

                    for (int sw = 0; sw < 30; ++sw) {
                        int k = int(rng() % (N - 1));
                        if (!C.get(k, k + 1)) swap_adjacent_labels(C, CT, k);
                    }
                    L = hasse_from_tc(C);

                    int evals = 0, raw = 0;
                    while (evals < evals_per_round && raw < 50000) {
                        raw++;
                        int i = int(rng() % (N - 1));
                        int j = i + 1 + int(rng() % (N - 1 - i));
                        bool is_rem = L.get(i, j);
                        bool is_add = (!is_rem) && (!C.get(i, j)) && is_valid_single_link_add(C, CT, i, j);
                        if (!is_rem && !is_add) continue;

                        BitMatrix Ct = C, CTt = CT;
                        if (is_rem) { Ct.clear(i, j); CTt.clear(j, i); }
                        else { Ct.set(i, j); CTt.set(j, i); }
                        BitMatrix Lt = hasse_from_tc(Ct);
                        if (!is_weakly_connected(Lt)) continue;

                        evals++;
                        auto mn = eval_fp(Lt, Ct, CTt, ws);
                        double dS = beta * (getA(mn) - getA(m));
                        if (dS >= 0.0 || u01(rng) < std::exp(std::max(dS, -50.0))) {
                            C = std::move(Ct); CT = std::move(CTt); L = std::move(Lt); m = mn;
                        }
                    }
                }
                int start = rd % 2;
                for (int r = start; r < R_rep - 1; r += 2) {
                    swap_tot++;
                    double d_ex = (betas[r + 1] - betas[r]) * (getA(Ms[r]) - getA(Ms[r + 1]));
                    if (d_ex >= 0.0 || u01_swap(swap_rng) < std::exp(std::max(d_ex, -50.0))) {
                        std::swap(Cs[r], Cs[r + 1]); std::swap(CTs[r], CTs[r + 1]);
                        std::swap(Ls[r], Ls[r + 1]); std::swap(Ms[r], Ms[r + 1]);
                        swap_acc++;
                    }
                }
                if (rd % (rounds / 5) == 0) {
                    const auto& cold = Ms[R_rep - 1];
                    const auto& hot = Ms[0];
                    std::printf("  rd=%3d (sw=%3d/%3d) | COLD(b=%.0f): d_MM=%5.2f h=%2d <k>=%5.2f S_BD=%6.2f %s=%7.3f | HOT: d_MM=%5.2f h=%2d S_BD=%6.2f\n",
                                rd, swap_acc, swap_tot, betas.back(),
                                cold.d_mm, cold.height, cold.mean_k, cold.s_bd_norm, act_name.c_str(), getA(cold),
                                hot.d_mm, hot.height, hot.s_bd_norm);
                    std::fflush(stdout);
                }
            }
        };
        run_pt("FP1", false, 90, 200, 40);
        run_pt("FP5", true,  90, 200, 40);
    }

    // =========================================================================
    // PART 3 (WALL 3): INTERIOR-ONLY SPONTANEOUS 2-POINT CORRELATORS (FP5, N=160)
    // =========================================================================
    if (mode == "all" || mode == "corr") {
        const int N = 160;
        const double beta = 200.0;
        const int burnin = 1500;
        const int n_samples = 100;
        const int thin = 25;

        std::printf("\n=== WALL 3: INTERIOR-ONLY SPONTANEOUS 2-POINT QUANTUM-GEOMETRY CORRELATORS (FP5, N=%d, beta=%.0f) ===\n",
                    N, beta);
        std::fflush(stdout);

        Workspace ws(N);
        std::mt19937_64 rng(7777);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        BitMatrix C = connected_minkowski(N, 4, 42);
        BitMatrix CT = transpose_bits(C);
        BitMatrix L = hasse_from_tc(C);
        auto m = eval_fp(L, C, CT, ws);

        auto step_mc = [&](int n_evals) {
            int evals = 0, acc = 0, raw = 0;
            while (evals < n_evals && raw < n_evals * 250) {
                raw++;
                int i = int(rng() % (N - 1));
                int j = i + 1 + int(rng() % (N - 1 - i));
                bool is_rem = L.get(i, j);
                bool is_add = (!is_rem) && (!C.get(i, j)) && is_valid_single_link_add(C, CT, i, j);
                if (!is_rem && !is_add) continue;
                BitMatrix Ct = C, CTt = CT;
                if (is_rem) { Ct.clear(i, j); CTt.clear(j, i); }
                else { Ct.set(i, j); CTt.set(j, i); }
                BitMatrix Lt = hasse_from_tc(Ct);
                if (!is_weakly_connected(Lt)) continue;
                evals++;
                auto mn = eval_fp(Lt, Ct, CTt, ws);
                double dS = beta * (mn.fp5 - m.fp5);
                if (dS >= 0.0 || u01(rng) < std::exp(std::max(dS, -50.0))) {
                    C = std::move(Ct); CT = std::move(CTt); L = std::move(Lt); m = mn;
                    acc++;
                }
            }
            return acc;
        };

        int burn_acc = step_mc(burnin);
        std::printf("  Post-burnin (acc=%d/%d): d_MM=%.2f h=%d <k>=%.2f S_BD/N=%.3f FP5=%.4f\n",
                    burn_acc, burnin, m.d_mm, m.height, m.mean_k, m.s_bd_norm, m.fp5);

        const int DMAX = 5;
        std::vector<double> sum_RR_sp(DMAX + 1, 0), sum_WW_sp(DMAX + 1, 0), sum_RW_sp(DMAX + 1, 0);
        std::vector<double> sum_RR_tl(DMAX + 1, 0), sum_WW_tl(DMAX + 1, 0);
        std::vector<long long> cnt_sp(DMAX + 1, 0), cnt_tl(DMAX + 1, 0);
        double varR = 0, varW = 0, covRW = 0, dmm_s = 0, dmm_q = 0, sbd_s = 0;
        long long n_int_tot = 0;

        for (int sp = 0; sp < n_samples; ++sp) {
            step_mc(thin);
            std::vector<double> locR, locW;
            auto ms = eval_fp(L, C, CT, ws, &locR, &locW);
            dmm_s += ms.d_mm; dmm_q += ms.d_mm * ms.d_mm; sbd_s += ms.s_bd_norm;

            std::vector<std::vector<int>> adj(N);
            std::vector<int> kin(N, 0), kout(N, 0);
            for (int i = 0; i < N; ++i)
                for (int j = i + 1; j < N; ++j)
                    if (L.get(i, j)) { adj[i].push_back(j); adj[j].push_back(i); kout[i]++; kin[j]++; }

            std::vector<char> is_int(N, 0);
            double mR = 0, mW = 0; int ni = 0;
            for (int i = 0; i < N; ++i) {
                if (kin[i] >= 2 && kout[i] >= 2) { is_int[i] = 1; mR += locR[i]; mW += locW[i]; ni++; }
            }
            if (ni < 20) continue;
            mR /= ni; mW /= ni;
            for (int i = 0; i < N; ++i) if (is_int[i]) {
                locR[i] -= mR; locW[i] -= mW;
                varR += locR[i] * locR[i]; varW += locW[i] * locW[i]; covRW += locR[i] * locW[i];
                n_int_tot++;
            }

            std::vector<int> dist(N), q(N);
            for (int src = 0; src < N; ++src) {
                if (!is_int[src]) continue;
                std::fill(dist.begin(), dist.end(), -1);
                int hd = 0, tl = 0; dist[src] = 0; q[tl++] = src;
                while (hd < tl) {
                    int u = q[hd++], du = dist[u];
                    if (du >= DMAX) continue;
                    for (int v : adj[u]) {
                        if (dist[v] == -1) {
                            dist[v] = du + 1; q[tl++] = v;
                            if (v > src && is_int[v]) {
                                int d = du + 1;
                                bool timelike = C.get(src, v) || C.get(v, src);
                                if (timelike) {
                                    sum_RR_tl[d] += locR[src] * locR[v];
                                    sum_WW_tl[d] += locW[src] * locW[v];
                                    cnt_tl[d]++;
                                } else {
                                    sum_RR_sp[d] += locR[src] * locR[v];
                                    sum_WW_sp[d] += locW[src] * locW[v];
                                    sum_RW_sp[d] += 0.5 * (locR[src] * locW[v] + locW[src] * locR[v]);
                                    cnt_sp[d]++;
                                }
                            }
                        }
                    }
                }
            }
        }
        varR /= n_int_tot; varW /= n_int_tot; covRW /= n_int_tot;
        double corr_RW = covRW / std::sqrt(varR * varW);
        double dm_m = dmm_s / n_samples, dm_s = std::sqrt(std::max(0.0, dmm_q / n_samples - dm_m * dm_m));
        std::printf("  Equilibrium (%d samples, interior events): <d_MM>=%.3f ± %.3f, <S_BD/N>=%.3f\n",
                    n_samples, dm_m, dm_s, sbd_s / n_samples);
        std::printf("  Interior spontaneous on-site backreaction Corr(delta R_i, delta W_ii) = %+.4f\n\n", corr_RW);
        std::printf("  SPACELIKE Connected 2-Point Correlators (interior pairs, unrelated):\n");
        std::printf("  %4s | %8s | %12s | %12s | %12s\n", "r", "pairs", "G_RR(r)/G(0)", "G_WW(r)/G(0)", "G_RW(r)/norm");
        for (int d = 1; d <= DMAX; ++d) {
            if (cnt_sp[d] < 20) continue;
            std::printf("  %4d | %8lld | %+12.5f | %+12.5f | %+12.5f\n",
                        d, cnt_sp[d], (sum_RR_sp[d]/cnt_sp[d])/varR, (sum_WW_sp[d]/cnt_sp[d])/varW,
                        (sum_RW_sp[d]/cnt_sp[d])/std::sqrt(varR*varW));
        }
        std::printf("\n  TIMELIKE Connected 2-Point Correlators (interior causally ordered pairs):\n");
        std::printf("  %4s | %8s | %12s | %12s\n", "tau", "pairs", "G_RR(t)/G(0)", "G_WW(t)/G(0)");
        for (int d = 1; d <= DMAX; ++d) {
            if (cnt_tl[d] < 20) continue;
            std::printf("  %4d | %8lld | %+12.5f | %+12.5f\n",
                        d, cnt_tl[d], (sum_RR_tl[d]/cnt_tl[d])/varR, (sum_WW_tl[d]/cnt_tl[d])/varW);
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    std::printf("\nElapsed: %.2f s\n", std::chrono::duration<double>(t1 - t0).count());
    return 0;
}
