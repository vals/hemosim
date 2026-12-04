// hemosim fit: per-stratum denoised embedding, exact nearest neighbours, effect tables.
#pragma once
#include "util.hpp"

struct FitOpts {
    std::string in, out, col_type = "cell_type", col_sample = "sample", col_cond, control;
    int K = 16, n_genes = 2000, d_max = 40, threads = 0;
    size_t min_cells = 30, min_stratum = 50, n_calibrate = 2000;
    double theta = 100.0, margin = 1.1, effect_shrink = 3.0;
    int m = 4; double alpha = 1.0, kernel = 0.25, anchor_cap = 0.5, phi_max = 3.0, burst = 0.15, phi_scale = 0.3, anchor_cap_far = 0.5; bool residual = true;
    uint64_t seed = 1;
    bool mtx_cells_by_genes = false;
    double cross_penalty = -1.0;   // < 0: neighbours only within the cell's own sample (when it is large enough)
    double restore = 0.5;          // 0..1: how much of the between-cell variation lost to blending is put back
};

// ---- small dense linear algebra -------------------------------------------------------
// Orthonormalise the columns of a row-major n x r matrix (modified Gram-Schmidt, twice).
static void orthonormalize(std::vector<float>& A, size_t n, size_t r) {
    std::vector<double> col(n);
    for (size_t k = 0; k < r; ++k) {
        for (size_t i = 0; i < n; ++i) col[i] = A[i * r + k];
        for (int pass = 0; pass < 2; ++pass)
            for (size_t l = 0; l < k; ++l) {
                double dot = 0;
                for (size_t i = 0; i < n; ++i) dot += col[i] * A[i * r + l];
                for (size_t i = 0; i < n; ++i) col[i] -= dot * A[i * r + l];
            }
        double nrm = 0;
        for (size_t i = 0; i < n; ++i) nrm += col[i] * col[i];
        nrm = std::sqrt(nrm);
        const double inv = nrm > 1e-12 ? 1.0 / nrm : 0.0;
        for (size_t i = 0; i < n; ++i) A[i * r + k] = (float)(col[i] * inv);
    }
}

// Cyclic Jacobi eigen-decomposition of a symmetric r x r matrix. Eigenvalues descending,
// eigenvectors in the columns of V.
static void jacobi_eigen(std::vector<double> C, size_t r, std::vector<double>& evals, std::vector<double>& V) {
    V.assign(r * r, 0.0);
    for (size_t i = 0; i < r; ++i) V[i * r + i] = 1.0;
    for (int sweep = 0; sweep < 60; ++sweep) {
        double off = 0;
        for (size_t p = 0; p < r; ++p) for (size_t q = p + 1; q < r; ++q) off += C[p * r + q] * C[p * r + q];
        if (off < 1e-22) break;
        for (size_t p = 0; p < r; ++p)
            for (size_t q = p + 1; q < r; ++q) {
                double apq = C[p * r + q];
                if (std::fabs(apq) < 1e-300) continue;
                double theta = (C[q * r + q] - C[p * r + p]) / (2.0 * apq);
                double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
                double c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
                for (size_t k = 0; k < r; ++k) {
                    double akp = C[k * r + p], akq = C[k * r + q];
                    C[k * r + p] = c * akp - s * akq; C[k * r + q] = s * akp + c * akq;
                }
                for (size_t k = 0; k < r; ++k) {
                    double apk = C[p * r + k], aqk = C[q * r + k];
                    C[p * r + k] = c * apk - s * aqk; C[q * r + k] = s * apk + c * aqk;
                }
                for (size_t k = 0; k < r; ++k) {
                    double vkp = V[k * r + p], vkq = V[k * r + q];
                    V[k * r + p] = c * vkp - s * vkq; V[k * r + q] = s * vkp + c * vkq;
                }
            }
    }
    std::vector<size_t> order(r);
    for (size_t i = 0; i < r; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return C[a * r + a] > C[b * r + b]; });
    evals.resize(r);
    std::vector<double> V2(r * r);
    for (size_t k = 0; k < r; ++k) {
        evals[k] = C[order[k] * r + order[k]];
        for (size_t i = 0; i < r; ++i) V2[i * r + k] = V[i * r + order[k]];
    }
    V.swap(V2);
}

struct Embedding { int d = 0; std::vector<float> that; double edge = 0, top = 0, sigma0 = 0;
                   std::vector<uint32_t> genes; std::vector<float> load, share; };   // load: d x genes (unit-norm gene loadings); share: gene's share of all counts

// Analytic Pearson residuals of the most expressed genes -> randomized PCA -> keep
// components above the Marchenko-Pastur noise edge, each score shrunk by its reliability.
static Embedding embed(const Csr& X, const std::vector<uint32_t>& cells, const FitOpts& o, uint64_t seed) {
    Embedding E;
    const size_t n = cells.size(), g = X.g;
    if (n < o.min_cells) return E;
    std::vector<double> tot(g, 0.0);
    for (uint32_t c : cells) for (uint64_t k = X.indptr[c]; k < X.indptr[c + 1]; ++k) tot[X.idx[k]] += X.val[k];
    std::vector<uint32_t> genes;
    for (uint32_t i = 0; i < g; ++i) if (tot[i] > 0) genes.push_back(i);
    size_t G = std::min<size_t>((size_t)o.n_genes, genes.size());
    if (G < 20) return E;
    std::nth_element(genes.begin(), genes.begin() + (long)G - 1, genes.end(), [&](uint32_t a, uint32_t b) { return tot[a] > tot[b]; });
    genes.resize(G); std::sort(genes.begin(), genes.end());
    std::vector<int32_t> col(g, -1);
    for (size_t c = 0; c < G; ++c) col[genes[c]] = (int32_t)c;
    std::vector<double> lib(n, 0.0); double total = 0;
    for (size_t j = 0; j < n; ++j) {
        uint32_t c = cells[j];
        for (uint64_t k = X.indptr[c]; k < X.indptr[c + 1]; ++k) if (col[X.idx[k]] >= 0) lib[j] += X.val[k];
        total += lib[j];
    }
    std::vector<double> p(G);
    for (size_t c = 0; c < G; ++c) p[c] = tot[genes[c]] / total;
    const float clip = (float)std::sqrt((double)n);
    const double theta = o.theta;
    std::vector<float> R(n * G);
    parallel_for(n, o.threads, 64, [&](size_t b, size_t e, int) {
        for (size_t j = b; j < e; ++j) {
            float* row = &R[j * G]; const double L = lib[j];
            for (size_t c = 0; c < G; ++c) {
                double mu = L * p[c];
                row[c] = mu > 0 ? (float)std::max(-(double)clip, -mu / std::sqrt(mu + mu * mu / theta)) : 0.f;
            }
            uint32_t cell = cells[j];
            for (uint64_t k = X.indptr[cell]; k < X.indptr[cell + 1]; ++k) {
                int32_t c = col[X.idx[k]];
                if (c < 0) continue;
                double mu = L * p[(size_t)c];
                double r = (X.val[k] - mu) / std::sqrt(mu + mu * mu / theta);
                row[c] = (float)std::min((double)clip, std::max(-(double)clip, r));
            }
        }
    });
    std::vector<double> mean(G, 0.0), var(G, 0.0);
    for (size_t j = 0; j < n; ++j) { const float* row = &R[j * G]; for (size_t c = 0; c < G; ++c) mean[c] += row[c]; }
    for (auto& m : mean) m /= (double)n;
    parallel_for(n, o.threads, 256, [&](size_t b, size_t e, int) {
        for (size_t j = b; j < e; ++j) { float* row = &R[j * G]; for (size_t c = 0; c < G; ++c) row[c] -= (float)mean[c]; }
    });
    for (size_t j = 0; j < n; ++j) { const float* row = &R[j * G]; for (size_t c = 0; c < G; ++c) var[c] += (double)row[c] * row[c]; }
    for (auto& v : var) v /= (double)(n - 1);
    std::vector<double> vs = var;
    std::nth_element(vs.begin(), vs.begin() + (long)(G / 2), vs.end());
    const double noise = vs[G / 2];
    E.edge = noise * std::pow(1.0 + std::sqrt((double)G / (double)n), 2.0);

    const size_t r = std::min<size_t>((size_t)o.d_max + 20, std::min(n - 1, G));
    Rng rng(seed, 0x51ED);
    std::vector<float> Z(G * r), Y(n * r);
    for (auto& z : Z) z = (float)rng.normal();
    auto mulRZ = [&] {     // Y = R Z
        parallel_for(n, o.threads, 32, [&](size_t b, size_t e, int) {
            std::vector<float> acc(r);
            for (size_t j = b; j < e; ++j) {
                std::fill(acc.begin(), acc.end(), 0.f);
                const float* row = &R[j * G];
                for (size_t c = 0; c < G; ++c) { const float x = row[c]; const float* z = &Z[c * r]; for (size_t k = 0; k < r; ++k) acc[k] += x * z[k]; }
                std::copy(acc.begin(), acc.end(), &Y[j * r]);
            }
        });
    };
    auto mulRtY = [&] {    // Z = R' Y
        int T = std::max(1, o.threads);
        std::vector<std::vector<float>> part((size_t)T, std::vector<float>(G * r, 0.f));
        parallel_for(n, T, 32, [&](size_t b, size_t e, int t) {
            float* acc = part[(size_t)t].data();
            for (size_t j = b; j < e; ++j) {
                const float* row = &R[j * G]; const float* y = &Y[j * r];
                for (size_t c = 0; c < G; ++c) { const float x = row[c]; float* z = &acc[c * r]; for (size_t k = 0; k < r; ++k) z[k] += x * y[k]; }
            }
        });
        std::fill(Z.begin(), Z.end(), 0.f);
        for (auto& pt : part) for (size_t i = 0; i < Z.size(); ++i) Z[i] += pt[i];
    };
    mulRZ();
    for (int it = 0; it < 5; ++it) { orthonormalize(Y, n, r); mulRtY(); orthonormalize(Z, G, r); mulRZ(); }
    orthonormalize(Y, n, r); mulRtY();
    std::vector<double> C(r * r, 0.0);
    for (size_t c = 0; c < G; ++c) { const float* z = &Z[c * r]; for (size_t a = 0; a < r; ++a) for (size_t b2 = a; b2 < r; ++b2) C[a * r + b2] += (double)z[a] * z[b2]; }
    for (size_t a = 0; a < r; ++a) for (size_t b2 = 0; b2 < a; ++b2) C[a * r + b2] = C[b2 * r + a];
    std::vector<double> ev, V;
    jacobi_eigen(C, r, ev, V);
    int d = 0;
    while (d < o.d_max && d < (int)r && ev[(size_t)d] / (double)(n - 1) > o.margin * E.edge) ++d;
    E.d = d; E.top = ev[0] / (double)(n - 1);
    if (d == 0) return E;
    E.that.resize(n * (size_t)d);
    std::vector<double> rel((size_t)d);
    double r2 = 0;
    for (int k = 0; k < d; ++k) { double lam = ev[(size_t)k] / (double)(n - 1); rel[(size_t)k] = (lam - E.edge) / lam; r2 += rel[(size_t)k] * rel[(size_t)k]; }
    // Expected distance between two noisy observations of the same latent state.
    E.sigma0 = std::sqrt(2.0 * E.edge * r2);
    // Gene loadings of the kept components (right singular vectors), and each gene's share of
    // the cell type's counts: what is needed to move a cell along a latent direction in count space.
    E.genes = genes; E.load.assign((size_t)d * G, 0.f); E.share.resize(G);
    {
        double all = 0; for (double v : tot) all += v;
        for (size_t c = 0; c < G; ++c) E.share[c] = (float)(tot[genes[c]] / std::max(all, 1.0));
        for (int k = 0; k < d; ++k) {
            const double inv = 1.0 / std::sqrt(std::max(ev[(size_t)k], 1e-30));
            for (size_t c = 0; c < G; ++c) {
                double sm = 0; const float* z = &Z[c * r];
                for (size_t a = 0; a < r; ++a) sm += (double)z[a] * V[a * r + (size_t)k];
                E.load[(size_t)k * G + c] = (float)(sm * inv);
            }
        }
    }
    parallel_for(n, o.threads, 256, [&](size_t b, size_t e, int) {
        for (size_t j = b; j < e; ++j) {
            const float* y = &Y[j * r];
            for (int k = 0; k < d; ++k) {
                double s = 0;                      // score = (Y V)_jk * sigma_k; Y V already carries sigma via R = Y Z'
                for (size_t a = 0; a < r; ++a) s += y[a] * V[a * r + (size_t)k];
                E.that[j * (size_t)d + (size_t)k] = (float)(s * std::sqrt(std::max(ev[(size_t)k], 0.0)) * rel[(size_t)k]);
            }
        }
    });
    return E;
}

struct Model {
    Csr X;
    std::vector<std::string> genes;
    Factor type, sample, cond;                 // per cell
    std::vector<int32_t> sample_cond;          // condition code of each sample (-1 if no conditions)
    std::vector<uint32_t> lib;
    int K = 0;
    std::vector<int32_t> nn; std::vector<float> nnd, bandwidth;
    std::vector<float> rho_type, tau2;         // types x genes
    std::vector<std::vector<float>> logfc;     // per condition: types x genes (natural log); control is all zero
    std::vector<std::vector<double>> comp;     // per condition: log composition shift per type
    std::vector<int32_t> n_samples_cond;
    std::string control;
    bool has_effects = false;
    // generative settings (fixed at fit time, because the residual dispersion is calibrated to them)
    int m = 4; double alpha = 1.0, kernel = 0.25, anchor_cap = 0.5, anchor_cap_far = 0.5;
    std::vector<float> phi;                    // types x genes: residual dispersion, quantised to PHI_LEVELS
    std::vector<uint8_t> phi_level;            // same, as level index (0 = none)
    // variance restoration: latent coordinates and gene loadings, padded to D dims and GS genes per type
    double restore = 0.0, theta = 100.0; size_t D = 0, GS = 0;
    std::vector<float> zhat, zc;               // cells x D: denoised latent position; mean position of the cell's neighbourhood
    std::vector<int32_t> tilt_dim;             // types x 2: latent dims, embedding genes
    std::vector<uint32_t> tilt_genes;          // types x GS
    std::vector<float> tilt_load, tilt_share;  // types x D x GS; types x GS
};

static const int PHI_LEVELS = 32;
static const uint8_t ATOMIC = 255;            // sparse gene: a cell's UMIs of this gene are kept or dropped together
static inline double phi_of_level(int l) { return l <= 0 ? 0.0 : 0.01 * std::pow(300.0, (double)(l - 1) / (PHI_LEVELS - 1)); }
static inline int level_of_phi(double phi) {
    if (phi < 0) return ATOMIC;
    if (phi < 0.007) return 0;
    int l = 1 + (int)std::lround(std::log(phi / 0.01) / std::log(300.0) * (PHI_LEVELS - 1));
    return std::max(1, std::min(PHI_LEVELS, l));
}

// The random blend behind one simulated cell: the anchor plus m-1 of its neighbours, with
// Dirichlet weights. Neighbours within noise distance of the anchor (as close as two
// noisy copies of one state would be) keep full weight; weight decays with the excess
// distance beyond that. The anchor's own share is capped.
struct Blend { uint32_t cell[65]; double w[65]; size_t m = 0; };
// With `load` (how much of each reference cell earlier simulated cells have already asked
// for), less-used neighbours are preferred, which spreads use evenly over the reference.
static inline void draw_blend(const Model& M, size_t a, Rng& rng, Blend& B, const float* load = nullptr, double balance = 0.0) {
    const size_t K = (size_t)M.K;
    const int32_t* nb = &M.nn[a * K]; const float* nd = &M.nnd[a * K];
    uint32_t order[64]; size_t kv = 0;
    for (size_t k = 0; k < K && k < 64; ++k) if (nb[k] >= 0) order[kv++] = (uint32_t)k;
    const size_t m = std::min<size_t>((size_t)M.m, kv + 1);
    const double s0 = M.bandwidth[a], h2 = s0 * s0 * M.kernel * M.kernel;
    auto draw = [&] { return M.alpha == 1.0 ? rng.exponential() : rng.gamma(M.alpha); };
    B.m = m; B.cell[0] = (uint32_t)a; B.w[0] = draw();
    double ksum = 0;
    double pref[64];
    if (load) {
        float lo = 3.0e38f;
        for (size_t k = 0; k < kv; ++k) lo = std::min(lo, load[nb[order[k]]]);
        for (size_t k = 0; k < kv; ++k) pref[k] = std::exp(-balance * (double)(load[nb[order[k]]] - lo));
    }
    for (size_t i = 0; i + 1 < m; ++i) {
        size_t r;
        if (load) {            // weighted pick without replacement among the neighbours not yet taken
            double tot = 0; for (size_t k = i; k < kv; ++k) tot += pref[k];
            double u = rng.uniform() * tot; r = i;
            while (r + 1 < kv && u >= pref[r]) { u -= pref[r]; ++r; }
            std::swap(pref[i], pref[r]);
        } else r = i + rng.below((uint32_t)(kv - i));
        std::swap(order[i], order[r]);
        B.cell[i + 1] = (uint32_t)nb[order[i]];
        double wi = draw(), kf = 1.0;
        if (h2 > 0) { double ex = (double)nd[order[i]] * nd[order[i]] - s0 * s0; if (ex > 0) kf = std::exp(-0.5 * ex / h2); }
        ksum += kf; B.w[i + 1] = wi * kf;
    }
    double sum = 0;
    for (size_t i = 0; i < m; ++i) sum += B.w[i];
    for (size_t i = 0; i < m; ++i) B.w[i] /= sum;
    // The anchor's share is capped. When its neighbours are far beyond noise distance (mean
    // kernel factor near 0) the cap rises toward anchor_cap_far: an isolated cell is not
    // forced to take half its counts from cells that do not resemble it.
    const double kbar = m > 1 ? ksum / (double)(m - 1) : 1.0;
    const double cap = M.anchor_cap + (M.anchor_cap_far - M.anchor_cap) * (1.0 - kbar);
    if (m > 1 && B.w[0] > cap) {
        double rest = 1.0 - B.w[0];
        if (rest > 1e-12) { for (size_t i = 1; i < m; ++i) B.w[i] *= (1.0 - cap) / rest; B.w[0] = cap; }
    }
}

// Blending pulls a simulated cell toward the centre of its neighbourhood, so the blended
// population varies less along real expression programs than real cells do. This puts that
// variation back: the blend's deviation from the neighbourhood centre, in the denoised latent
// space, is stretched by 1/sqrt(sum w^2) (the factor that restores the neighbourhood's own
// covariance, as in a variance-corrected smoothed bootstrap), and the extra shift is turned
// into per-gene multipliers through the gene loadings. Fills f[gene] for the cell type's
// embedding genes (the caller resets them to 1) and the factor that keeps depth fixed.
static inline bool compute_tilt(const Model& M, size_t a, const Blend& B, float* f, float* buf, double& pscale) {
    if (M.restore <= 0 || B.m < 2 || M.D == 0) return false;
    const size_t t = (size_t)M.type.code[a], d = (size_t)M.tilt_dim[2 * t], Gs = (size_t)M.tilt_dim[2 * t + 1], D = M.D, GS = M.GS;
    if (d == 0) return false;
    double sw2 = 0;
    for (size_t i = 0; i < B.m; ++i) sw2 += B.w[i] * B.w[i];
    const double amp = M.restore * (1.0 / std::sqrt(sw2) - 1.0);
    if (amp < 1e-4) return false;
    std::fill(buf, buf + Gs, 0.f);
    const float* zc = &M.zc[a * D]; const float* V = &M.tilt_load[t * D * GS];
    for (size_t k = 0; k < d; ++k) {
        double s = 0;
        for (size_t i = 0; i < B.m; ++i) s += B.w[i] * (double)M.zhat[(size_t)B.cell[i] * D + k];
        const float c = (float)(amp * (s - (double)zc[k])); const float* v = V + k * GS;
        for (size_t g = 0; g < Gs; ++g) buf[g] += c * v[g];
    }
    const uint32_t* genes = &M.tilt_genes[t * GS]; const float* sh = &M.tilt_share[t * GS];
    const float La = (float)M.lib[a], it = (float)(1.0 / M.theta);
    for (size_t g = 0; g < Gs; ++g) {
        float dl = buf[g] * std::sqrt(1.f / (La * sh[g]) + it);      // residual shift -> relative shift of the expected count
        dl = std::min(1.5f, std::max(-1.5f, dl));
        f[genes[g]] = dl >= 0 ? 1.f + dl + 0.5f * dl * dl : 1.f / (1.f - dl + 0.5f * dl * dl);
    }
    // keep the cell's expected depth exactly where it was: total of this blend's own expected counts after the shift
    double tot = 0;
    for (size_t i = 0; i < B.m; ++i) {
        const uint32_t c = B.cell[i]; double sc = 0;
        for (uint64_t k = M.X.indptr[c]; k < M.X.indptr[c + 1]; ++k) sc += (double)M.X.val[k] * (double)f[M.X.idx[k]];
        tot += B.w[i] * sc / (double)M.lib[c];
    }
    pscale = 1.0 / std::max(0.25, tot);
    return true;
}
static inline void reset_tilt(const Model& M, size_t a, float* f) {
    const size_t t = (size_t)M.type.code[a], Gs = (size_t)M.tilt_dim[2 * t + 1]; const uint32_t* genes = &M.tilt_genes[t * M.GS];
    for (size_t g = 0; g < Gs; ++g) f[genes[g]] = 1.f;
}

// Cell-specific variation per cell type and gene. Blending neighbours averages away each
// cell's own bursts, so blended cells would detect too many genes.
//  - Sparse genes (detected in under `burst` of the type's cells) are thinned per entry:
//    a source cell's UMIs of that gene are kept or dropped as a unit. That preserves the
//    detection rate and the distribution of non-zero counts exactly.
//  - Other genes get a gamma multiplier whose CV^2 (phi) makes the simulator's own
//    expected zero fraction match the real one; for genes that are almost never zero,
//    phi makes the variance match instead.
static void calibrate_residual(Model& M, const FitOpts& o) {
    const size_t n = M.X.n, G = M.X.g, T = M.type.levels.size();
    M.phi.assign(T * G, 0.f); M.phi_level.assign(T * G, 0);
    const std::vector<double> grid = {0.0, 0.02, 0.05, 0.1, 0.2, 0.35, 0.6, 1.0, 1.7, o.phi_max};
    const size_t NG = grid.size();
    std::vector<std::vector<uint32_t>> by_type(T);
    for (size_t j = 0; j < n; ++j) by_type[(size_t)M.type.code[j]].push_back((uint32_t)j);
    for (size_t t = 0; t < T; ++t) {
        std::vector<uint32_t> cal = by_type[t];
        if (cal.size() < 5) continue;
        Rng pick(o.seed, 0xCA11B000 + t);
        for (size_t k = cal.size(); k > 1; --k) std::swap(cal[k - 1], cal[pick.below((uint32_t)k)]);
        if (cal.size() > o.n_calibrate) cal.resize(o.n_calibrate);
        const size_t nc = cal.size();
        std::vector<double> zeros(G, (double)by_type[t].size()), sy(G, 0.0), sy2(G, 0.0);
        for (uint32_t c : by_type[t])
            for (uint64_t k = M.X.indptr[c]; k < M.X.indptr[c + 1]; ++k) { uint32_t g = M.X.idx[k]; double y = M.X.val[k]; zeros[g] -= 1; sy[g] += y; sy2[g] += y * y; }
        const int TH = std::max(1, o.threads);
        std::vector<std::vector<double>> Z((size_t)TH, std::vector<double>(NG * G, 0.0)), touch((size_t)TH, std::vector<double>(G, 0.0)),
            smu((size_t)TH, std::vector<double>(G, 0.0)), smu2((size_t)TH, std::vector<double>(G, 0.0));
        parallel_for(nc, TH, 16, [&](size_t b, size_t e, int th) {
            std::vector<double> mu(G, 0.0), lam(G, 0.0); std::vector<uint32_t> touched; Blend B;
            std::vector<float> tf(G, 1.f), tbuf(std::max<size_t>(M.GS, 1));
            double* z = Z[(size_t)th].data(); double* tc = touch[(size_t)th].data(); double* a1 = smu[(size_t)th].data(); double* a2 = smu2[(size_t)th].data();
            for (size_t i = b; i < e; ++i) {
                const size_t a = cal[i];
                Rng rng(o.seed, 0xCA000000ULL + a);
                draw_blend(M, a, rng, B);
                double pscale = 1.0;
                const bool tilt = compute_tilt(M, a, B, tf.data(), tbuf.data(), pscale);
                touched.clear();
                for (size_t q = 0; q < B.m; ++q) {
                    const uint32_t c = B.cell[q]; const double pr = B.w[q] * (double)M.lib[a] / (double)M.lib[c] * pscale;
                    // exact zero probability of binomial thinning is (1 - p)^count, which matters for the
                    // anchor, whose keep probability can be as high as the cap
                    const double zr = pr < 0.999 ? -std::log1p(-pr) : pr;
                    for (uint64_t k = M.X.indptr[c]; k < M.X.indptr[c + 1]; ++k) {
                        uint32_t g = M.X.idx[k];
                        if (mu[g] == 0.0) touched.push_back(g);
                        const double tg = tf[g];
                        mu[g] += pr * tg * M.X.val[k]; lam[g] += zr * tg * M.X.val[k];
                    }
                }
                if (tilt) reset_tilt(M, a, tf.data());
                for (uint32_t g : touched) {
                    const double v = mu[g], l = lam[g]; mu[g] = 0.0; lam[g] = 0.0;
                    tc[g] += 1; a1[g] += v; a2[g] += v * v;
                    z[g] += std::exp(-l);
                    for (size_t k = 1; k < NG; ++k) z[k * G + g] += std::exp(-std::log1p(grid[k] * l) / grid[k]);
                }
            }
        });
        for (int th = 1; th < TH; ++th) {
            for (size_t i = 0; i < NG * G; ++i) Z[0][i] += Z[(size_t)th][i];
            for (size_t g = 0; g < G; ++g) { touch[0][g] += touch[(size_t)th][g]; smu[0][g] += smu[(size_t)th][g]; smu2[0][g] += smu2[(size_t)th][g]; }
        }
        const double nt = (double)by_type[t].size();
        for (size_t g = 0; g < G; ++g) {
            if (touch[0][g] == 0) continue;
            if (1.0 - zeros[g] / nt < o.burst) { M.phi_level[t * G + g] = ATOMIC; M.phi[t * G + g] = -1.f; continue; }
            if (!o.residual) continue;
            auto zp = [&](size_t k) { return ((double)nc - touch[0][g] + Z[0][k * G + g]) / (double)nc; };
            const double z0 = zp(0), zobs = zeros[g] / nt;
            double phi = 0.0;
            if (z0 < 0.02) {
                const double m1 = smu[0][g] / (double)nc, m2 = smu2[0][g] / (double)nc;
                const double var_real = sy2[g] / nt - (sy[g] / nt) * (sy[g] / nt);
                phi = m2 > 0 ? (var_real - m1 - (m2 - m1 * m1)) / m2 : 0.0;
            } else if (z0 < 0.995 && zobs > z0) {
                phi = o.phi_max;
                for (size_t k = 1; k < NG; ++k) {
                    const double zk = zp(k);
                    if (zk >= zobs) { const double zl = zp(k - 1); phi = grid[k - 1] + (grid[k] - grid[k - 1]) * (zobs - zl) / std::max(zk - zl, 1e-12); break; }
                }
            }
            phi = std::min(o.phi_max, std::max(0.0, phi)) * o.phi_scale;
            const int l = level_of_phi(phi);
            M.phi_level[t * G + g] = (uint8_t)l; M.phi[t * G + g] = (float)phi_of_level(l);
        }
    }
}

static void fit_effects(Model& M, const FitOpts& o) {
    const size_t T = M.type.levels.size(), S = M.sample.levels.size(), G = M.X.g, Kc = M.cond.levels.size();
    const int ctrl = M.cond.level(o.control);
    if (ctrl < 0) die("control label '" + o.control + "' not found in condition column");
    std::vector<double> PB(T * S * G, 0.0), tot(T * S, 0.0), ncell(T * S, 0.0), nsamp(S, 0.0);
    for (size_t j = 0; j < M.X.n; ++j) {
        size_t ts = (size_t)M.type.code[j] * S + (size_t)M.sample.code[j];
        ncell[ts] += 1; nsamp[(size_t)M.sample.code[j]] += 1;
        double* row = &PB[ts * G];
        for (uint64_t k = M.X.indptr[j]; k < M.X.indptr[j + 1]; ++k) { row[M.X.idx[k]] += M.X.val[k]; tot[ts] += M.X.val[k]; }
    }
    M.tau2.assign(T * G, 0.f);
    M.logfc.assign(Kc, std::vector<float>(T * G, 0.f));
    M.comp.assign(Kc, std::vector<double>(T, 0.0));
    M.n_samples_cond.assign(Kc, 0);
    for (size_t s = 0; s < S; ++s) M.n_samples_cond[(size_t)M.sample_cond[s]]++;
    const double df0 = 10.0;
    parallel_for(T, o.threads, 1, [&](size_t tb, size_t te, int) {
        for (size_t t = tb; t < te; ++t) {
            std::vector<std::vector<size_t>> valid(Kc);
            for (size_t s = 0; s < S; ++s) if (ncell[t * S + s] >= 5) valid[(size_t)M.sample_cond[s]].push_back(s);
            double df = 0;
            for (auto& v : valid) if (v.size() > 1) df += (double)v.size() - 1;
            std::vector<double> raw(G, 0.0), s2(G, 0.0), pois(G, 0.0), mean_all(G, 0.0);
            std::vector<std::vector<double>> mean(Kc, std::vector<double>(G, 0.0));
            size_t nv = 0;
            for (auto& v : valid) nv += v.size();
            for (size_t g = 0; g < G; ++g) {
                double ss = 0, pz = 0, ma = 0;
                for (size_t k = 0; k < Kc; ++k) {
                    double m = 0;
                    std::vector<double> x(valid[k].size());
                    for (size_t a = 0; a < valid[k].size(); ++a) {
                        size_t ts = t * S + valid[k][a];
                        x[a] = std::log((PB[ts * G + g] + 0.5) / (tot[ts] + 1.0));
                        m += x[a]; pz += 1.0 / (PB[ts * G + g] + 0.5);
                    }
                    if (!x.empty()) m /= (double)x.size();
                    mean[k][g] = m; ma += m * (double)x.size();
                    for (double xv : x) ss += (xv - m) * (xv - m);
                }
                s2[g] = df > 0 ? ss / df : 0.0; pois[g] = nv ? pz / (double)nv : 0.0;
                raw[g] = s2[g] - pois[g]; mean_all[g] = nv ? ma / (double)nv : -30.0;
            }
            // expression-bin trend of the between-sample variance
            std::vector<size_t> order(G);
            for (size_t g = 0; g < G; ++g) order[g] = g;
            std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return mean_all[a] < mean_all[b]; });
            const size_t nb = 20; std::vector<double> trend(G, 0.0);
            for (size_t b = 0; b < nb; ++b) {
                size_t lo = b * G / nb, hi = (b + 1) * G / nb; double m = 0;
                for (size_t i = lo; i < hi; ++i) m += raw[order[i]];
                m = std::max(0.0, m / (double)std::max<size_t>(1, hi - lo));
                for (size_t i = lo; i < hi; ++i) trend[order[i]] = m;
            }
            for (size_t g = 0; g < G; ++g) {
                double tau = std::max(0.0, (df * raw[g] + df0 * trend[g]) / (df + df0));
                double totv = (df * s2[g] + df0 * (trend[g] + pois[g])) / (df + df0);
                M.tau2[t * G + g] = (float)tau;
                for (size_t k = 0; k < Kc; ++k) {
                    if ((int)k == ctrl || valid[k].empty() || valid[(size_t)ctrl].empty()) continue;
                    double delta = mean[k][g] - mean[(size_t)ctrl][g];
                    double se2 = totv * (1.0 / (double)valid[k].size() + 1.0 / (double)valid[(size_t)ctrl].size());
                    double f = delta != 0 ? std::max(0.0, 1.0 - o.effect_shrink * se2 / (delta * delta)) : 0.0;
                    M.logfc[k][t * G + g] = (float)(delta * f);
                }
            }
        }
    });
    for (size_t k = 0; k < Kc; ++k) {
        if ((int)k == ctrl) continue;
        for (size_t t = 0; t < T; ++t) {
            double a = 0, b = 0; int na = 0, nb2 = 0;
            for (size_t s = 0; s < S; ++s) {
                double pr = (ncell[t * S + s] + 0.5) / (nsamp[s] + 1.0);
                if ((size_t)M.sample_cond[s] == k) { a += std::log(pr); ++na; }
                if (M.sample_cond[s] == ctrl) { b += std::log(pr); ++nb2; }
            }
            M.comp[k][t] = (na && nb2) ? a / na - b / nb2 : 0.0;
        }
    }
    M.has_effects = true; M.control = o.control;
}

static void save_model(const Model& M, const std::string& dir) {
    std::string cmd = "mkdir -p '" + dir + "'";
    if (std::system(cmd.c_str()) != 0) die("cannot create " + dir);
    write_csr_dir(dir, M.X);
    npy_write(dir + "/lib.npy", M.lib);
    npy_write(dir + "/nn.npy", M.nn.data(), {M.X.n, (size_t)M.K});
    npy_write(dir + "/nnd.npy", M.nnd.data(), {M.X.n, (size_t)M.K});
    npy_write(dir + "/bandwidth.npy", M.bandwidth);
    const size_t T = M.type.levels.size();
    npy_write(dir + "/rho_type.npy", M.rho_type.data(), {T, M.X.g});
    npy_write(dir + "/phi.npy", M.phi.data(), {T, M.X.g});
    if (M.restore > 0 && M.D > 0) {
        npy_write(dir + "/zhat.npy", M.zhat.data(), {M.X.n, M.D});
        npy_write(dir + "/zc.npy", M.zc.data(), {M.X.n, M.D});
        npy_write(dir + "/tilt_dim.npy", M.tilt_dim.data(), {T, (size_t)2});
        npy_write(dir + "/tilt_genes.npy", M.tilt_genes.data(), {T, M.GS});
        npy_write(dir + "/tilt_load.npy", M.tilt_load.data(), {T, M.D, M.GS});
        npy_write(dir + "/tilt_share.npy", M.tilt_share.data(), {T, M.GS});
    }
    write_lines(dir + "/var.tsv", M.genes, "gene");
    std::vector<std::string> obs(M.X.n);
    for (size_t j = 0; j < M.X.n; ++j)
        obs[j] = M.type.levels[(size_t)M.type.code[j]] + "\t" + M.sample.levels[(size_t)M.sample.code[j]] + "\t" +
                 (M.cond.levels.empty() ? std::string("NA") : M.cond.levels[(size_t)M.cond.code[j]]);
    write_lines(dir + "/obs.tsv", obs, "cell_type\tsample\tcondition");
    std::vector<std::string> meta = {"version\t1", "n_cells\t" + std::to_string(M.X.n), "n_genes\t" + std::to_string(M.X.g),
                                     "K\t" + std::to_string(M.K), "m\t" + std::to_string(M.m), "alpha\t" + std::to_string(M.alpha),
                                     "kernel\t" + std::to_string(M.kernel), "anchor_cap\t" + std::to_string(M.anchor_cap), "anchor_cap_far\t" + std::to_string(M.anchor_cap_far), "restore\t" + std::to_string(M.D > 0 ? M.restore : 0.0), "theta\t" + std::to_string(M.theta), "has_effects\t" + std::to_string((int)M.has_effects), "control\t" + M.control};
    write_lines(dir + "/meta.tsv", meta, "key\tvalue");
    if (M.has_effects) {
        npy_write(dir + "/tau2.npy", M.tau2.data(), {T, M.X.g});
        std::vector<std::string> comp;
        for (size_t k = 0; k < M.cond.levels.size(); ++k) {
            npy_write(dir + "/logfc." + std::to_string(k) + ".npy", M.logfc[k].data(), {T, M.X.g});
            for (size_t t = 0; t < T; ++t)
                comp.push_back(M.cond.levels[k] + "\t" + M.type.levels[t] + "\t" + std::to_string(M.comp[k][t]));
        }
        write_lines(dir + "/composition.tsv", comp, "condition\tcell_type\tlog_shift");
    }
}

static Model load_model(const std::string& dir) {
    Model M;
    M.genes = read_lines(dir + "/var.tsv", true);
    M.X = read_csr_dir(dir, M.genes.size());
    Table obs = read_tsv(dir + "/obs.tsv");
    M.type = Factor(obs.col("cell_type")); M.sample = Factor(obs.col("sample")); M.cond = Factor(obs.col("condition"));
    M.sample_cond.assign(M.sample.levels.size(), 0);
    for (size_t j = 0; j < M.X.n; ++j) M.sample_cond[(size_t)M.sample.code[j]] = M.cond.code[j];
    M.lib = npy_read<uint32_t>(dir + "/lib.npy");
    std::vector<size_t> shape;
    M.nn = npy_read<int32_t>(dir + "/nn.npy", &shape); M.K = (int)shape[1];
    M.nnd = npy_read<float>(dir + "/nnd.npy");
    M.bandwidth = npy_read<float>(dir + "/bandwidth.npy");
    M.rho_type = npy_read<float>(dir + "/rho_type.npy");
    M.phi = npy_read<float>(dir + "/phi.npy");
    M.phi_level.resize(M.phi.size());
    for (size_t i = 0; i < M.phi.size(); ++i) M.phi_level[i] = (uint8_t)level_of_phi(M.phi[i]);
    Table meta = read_tsv(dir + "/meta.tsv");
    for (size_t i = 0; i < meta.rows(); ++i) {
        if (meta.data[0][i] == "has_effects") M.has_effects = meta.data[1][i] == "1";
        if (meta.data[0][i] == "control") M.control = meta.data[1][i];
        if (meta.data[0][i] == "m") M.m = std::stoi(meta.data[1][i]);
        if (meta.data[0][i] == "alpha") M.alpha = std::stod(meta.data[1][i]);
        if (meta.data[0][i] == "kernel") M.kernel = std::stod(meta.data[1][i]);
        if (meta.data[0][i] == "anchor_cap") { M.anchor_cap = std::stod(meta.data[1][i]); M.anchor_cap_far = M.anchor_cap; }
        if (meta.data[0][i] == "anchor_cap_far") M.anchor_cap_far = std::stod(meta.data[1][i]);
        if (meta.data[0][i] == "restore") M.restore = std::stod(meta.data[1][i]);
        if (meta.data[0][i] == "theta") M.theta = std::stod(meta.data[1][i]);
    }
    if (M.restore > 0) {
        std::vector<size_t> sh;
        M.zhat = npy_read<float>(dir + "/zhat.npy", &sh); M.D = sh[1];
        M.zc = npy_read<float>(dir + "/zc.npy");
        M.tilt_dim = npy_read<int32_t>(dir + "/tilt_dim.npy");
        M.tilt_genes = npy_read<uint32_t>(dir + "/tilt_genes.npy", &sh); M.GS = sh[1];
        M.tilt_load = npy_read<float>(dir + "/tilt_load.npy");
        M.tilt_share = npy_read<float>(dir + "/tilt_share.npy");
    }
    if (M.has_effects) {
        M.tau2 = npy_read<float>(dir + "/tau2.npy");
        for (size_t k = 0; k < M.cond.levels.size(); ++k) M.logfc.push_back(npy_read<float>(dir + "/logfc." + std::to_string(k) + ".npy"));
        M.comp.assign(M.cond.levels.size(), std::vector<double>(M.type.levels.size(), 0.0));
        Table c = read_tsv(dir + "/composition.tsv");
        for (size_t i = 0; i < c.rows(); ++i) {
            int k = M.cond.level(c.data[0][i]), t = M.type.level(c.data[1][i]);
            if (k >= 0 && t >= 0) M.comp[(size_t)k][(size_t)t] = std::stod(c.data[2][i]);
        }
        M.n_samples_cond.assign(M.cond.levels.size(), 0);
        for (size_t s = 0; s < M.sample.levels.size(); ++s) M.n_samples_cond[(size_t)M.sample_cond[s]]++;
    }
    return M;
}

static int run_fit(FitOpts o) {
    if (o.threads <= 0) o.threads = (int)std::max(1u, std::thread::hardware_concurrency());
    double t0 = now_sec();
    Model M;
    M.genes = read_lines(o.in + "/var.tsv", true);
    M.X = read_counts(o.in, M.genes.size(), o.mtx_cells_by_genes);
    Table obs = read_tsv(o.in + "/obs.tsv");
    if (obs.rows() != M.X.n) die("obs.tsv has " + std::to_string(obs.rows()) + " rows but the matrix has " + std::to_string(M.X.n) + " cells");
    M.type = Factor(obs.col(o.col_type)); M.sample = Factor(obs.col(o.col_sample));
    const size_t n = M.X.n, G = M.X.g, T = M.type.levels.size(), S = M.sample.levels.size();
    if (!o.col_cond.empty()) {
        M.cond = Factor(obs.col(o.col_cond));
        M.sample_cond.assign(S, -1);
        for (size_t j = 0; j < n; ++j) {
            int32_t& sc = M.sample_cond[(size_t)M.sample.code[j]];
            if (sc >= 0 && sc != M.cond.code[j]) die("sample '" + M.sample.levels[(size_t)M.sample.code[j]] + "' spans more than one condition");
            sc = M.cond.code[j];
        }
    }
    M.lib.assign(n, 0);
    for (size_t j = 0; j < n; ++j) {
        uint64_t s = 0;
        for (uint64_t k = M.X.indptr[j]; k < M.X.indptr[j + 1]; ++k) s += M.X.val[k];
        if (s == 0) die("cell " + std::to_string(j) + " has zero counts");
        M.lib[j] = (uint32_t)s;
    }
    M.rho_type.assign(T * G, 0.f);
    {
        std::vector<double> acc(T * G, 0.0), tt(T, 0.0);
        for (size_t j = 0; j < n; ++j) {
            size_t t = (size_t)M.type.code[j];
            for (uint64_t k = M.X.indptr[j]; k < M.X.indptr[j + 1]; ++k) acc[t * G + M.X.idx[k]] += M.X.val[k];
            tt[t] += M.lib[j];
        }
        for (size_t t = 0; t < T; ++t) for (size_t g = 0; g < G; ++g) M.rho_type[t * G + g] = (float)(acc[t * G + g] / std::max(1.0, tt[t]));
    }
    std::fprintf(stderr, "[fit] %zu cells x %zu genes, %zu cell types, %zu samples (read in %.1fs)\n", n, G, T, S, now_sec() - t0);

    // One embedding per cell type, learned from all samples together (more cells, so more
    // latent dimensions clear the noise edge). Neighbours are then searched within the
    // cell's own sample when that stratum is large enough, otherwise within its condition.
    const int K = o.K; M.K = K;
    M.nn.assign(n * (size_t)K, -1); M.nnd.assign(n * (size_t)K, 0.f); M.bandwidth.assign(n, 0.f);
    M.restore = o.restore; M.theta = o.theta;
    if (M.restore > 0) {
        M.D = (size_t)std::max(1, o.d_max); M.GS = (size_t)std::max(1, o.n_genes);
        M.zhat.assign(n * M.D, 0.f); M.zc.assign(n * M.D, 0.f); M.tilt_dim.assign(T * 2, 0);
        M.tilt_genes.assign(T * M.GS, 0); M.tilt_load.assign(T * M.D * M.GS, 0.f); M.tilt_share.assign(T * M.GS, 1.f);
    }
    std::vector<std::vector<uint32_t>> by_type(T);
    for (size_t j = 0; j < n; ++j) by_type[(size_t)M.type.code[j]].push_back((uint32_t)j);
    size_t types_embedded = 0, cells_embedded = 0, cross_sample = 0; double t1 = now_sec();
    for (size_t t = 0; t < T; ++t) {
        const auto& cells = by_type[t];
        const size_t nt = cells.size();
        if (nt < 2) continue;
        Embedding E = embed(M.X, cells, o, o.seed + t);
        const size_t d = (size_t)E.d;
        if (d > 0) { ++types_embedded; cells_embedded += nt; }
        std::vector<std::vector<uint32_t>> in_sample(S), in_cond(M.cond.levels.empty() ? 1 : M.cond.levels.size());
        for (size_t i = 0; i < nt; ++i) {
            in_sample[(size_t)M.sample.code[cells[i]]].push_back((uint32_t)i);
            in_cond[M.cond.levels.empty() ? 0 : (size_t)M.cond.code[cells[i]]].push_back((uint32_t)i);
        }
        for (size_t s = 0; s < S; ++s) {
            const auto& own = in_sample[s];
            if (own.empty()) continue;
            const std::vector<uint32_t>* cand = &own;
            if (own.size() < o.min_stratum || o.cross_penalty >= 0) {
                const auto& c = in_cond[M.cond.levels.empty() ? 0 : (size_t)M.sample_cond[s]];
                cand = c.size() > own.size() ? &c : &own;
                if (cand != &own) cross_sample += own.size();
            }
            const size_t nc = cand->size();
            if (nc < 2) continue;
            const size_t kk = std::min<size_t>((size_t)K, nc - 1);
            const float pen = (float)(std::max(0.0, o.cross_penalty) * E.sigma0 * E.sigma0);
            if (d > 0) {
                parallel_for(own.size(), o.threads, 64, [&](size_t b, size_t e, int) {
                    std::vector<std::pair<float, uint32_t>> cd(nc);
                    for (size_t ii = b; ii < e; ++ii) {
                        const uint32_t i = own[ii]; const float* a = &E.that[(size_t)i * d];
                        for (size_t jj = 0; jj < nc; ++jj) {
                            const uint32_t j = (*cand)[jj]; const float* q = &E.that[(size_t)j * d]; float sm = 0;
                            for (size_t k = 0; k < d; ++k) { float df = a[k] - q[k]; sm += df * df; }
                            if (pen > 0 && M.sample.code[cells[j]] != (int32_t)s) sm += pen;   // other mouse: counts as farther away
                            cd[jj] = {j == i ? 3.0e38f : sm, j};
                        }
                        std::partial_sort(cd.begin(), cd.begin() + (long)kk, cd.end());
                        for (size_t k = 0; k < kk; ++k) {
                            M.nn[(size_t)cells[i] * (size_t)K + k] = (int32_t)cells[cd[k].second];
                            M.nnd[(size_t)cells[i] * (size_t)K + k] = std::sqrt(cd[k].first);
                        }
                    }
                });
                for (uint32_t i : own) M.bandwidth[cells[i]] = (float)E.sigma0;
            } else {             // no detectable structure in this cell type: cells are exchangeable
                Rng rng(o.seed, 0xABCD00 + t * 1000 + s);
                std::vector<uint32_t> others;
                for (uint32_t i : own) {
                    others.clear();
                    for (uint32_t j : *cand) if (j != i) others.push_back(j);
                    for (size_t k = 0; k < kk; ++k) {
                        size_t r = k + rng.below((uint32_t)(others.size() - k)); std::swap(others[k], others[r]);
                        M.nn[(size_t)cells[i] * (size_t)K + k] = (int32_t)cells[others[k]];
                    }
                }
            }
        }
        if (M.restore > 0 && d > 0) {       // keep what variance restoration needs
            const size_t Gs = E.genes.size(), D = M.D, GS = M.GS;
            M.tilt_dim[2 * t] = (int32_t)d; M.tilt_dim[2 * t + 1] = (int32_t)Gs;
            for (size_t c = 0; c < Gs; ++c) { M.tilt_genes[t * GS + c] = E.genes[c]; M.tilt_share[t * GS + c] = std::max(E.share[c], 1e-12f); }
            for (size_t k = 0; k < d; ++k) std::copy(&E.load[k * Gs], &E.load[k * Gs] + Gs, &M.tilt_load[(t * D + k) * GS]);
            for (size_t i = 0; i < nt; ++i) std::copy(&E.that[i * d], &E.that[i * d] + d, &M.zhat[(size_t)cells[i] * D]);
            for (size_t i = 0; i < nt; ++i) {   // centre of each cell's neighbourhood
                const size_t c = cells[i]; float* zc = &M.zc[c * D]; size_t cnt = 1;
                for (size_t k = 0; k < d; ++k) zc[k] = M.zhat[c * D + k];
                for (size_t q = 0; q < (size_t)K; ++q) {
                    const int32_t j = M.nn[c * (size_t)K + q];
                    if (j < 0) continue;
                    ++cnt; for (size_t k = 0; k < d; ++k) zc[k] += M.zhat[(size_t)j * D + k];
                }
                for (size_t k = 0; k < d; ++k) zc[k] /= (float)cnt;
            }
        }
    }
    std::fprintf(stderr, "[fit] neighbours: %zu of %zu cell types have latent structure (%zu of %zu cells); %zu cells borrow neighbours across samples; %.1fs\n",
                 types_embedded, T, cells_embedded, n, cross_sample, now_sec() - t1);
    M.m = std::min(o.m, 64); M.alpha = o.alpha; M.kernel = o.kernel; M.anchor_cap = o.anchor_cap; M.anchor_cap_far = std::max(o.anchor_cap, o.anchor_cap_far);
    double t2 = now_sec();
    calibrate_residual(M, o);
    {
        size_t nz = 0, na = 0;
        for (uint8_t l : M.phi_level) { nz += l > 0 && l != ATOMIC; na += l == ATOMIC; }
        std::fprintf(stderr, "[fit] cell-specific variation: %zu gene x cell-type entries with residual dispersion, %zu thinned per entry, %.1fs\n", nz, na, now_sec() - t2);
    }
    if (!o.col_cond.empty()) {
        if (o.control.empty()) die("--condition needs --control <label>");
        fit_effects(M, o);
        std::fprintf(stderr, "[fit] effect tables for %zu conditions against control '%s'\n", M.cond.levels.size() - 1, o.control.c_str());
    }
    save_model(M, o.out);
    std::fprintf(stderr, "[fit] model written to %s (total %.1fs)\n", o.out.c_str(), now_sec() - t0);
    return 0;
}
