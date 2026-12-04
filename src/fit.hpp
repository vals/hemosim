// hemosim fit: estimate the generative model from a reference count matrix.
#pragma once
#include "model.hpp"
#include "linalg.hpp"

struct FitOpts {
    std::string in, out, col_type = "cell_type", col_sample = "sample", col_cond, control;
    int n_genes = 2000, d_max = 40, kmax = 64, threads = 0, svd_passes = 5, svd_extra = 20;
    double theta = 100.0, margin = 1.1, cond_prior = 5.0, donor_prior = 5.0, phi_scale = 0.7, cpc = 40.0, wprior = 2.0, vfloor = 0.05, floor = 0.05, h = 0.1;
    size_t n_cal = 2000, min_cells = 30;
    bool kde = true;
    uint64_t seed = 1;
    bool mtx_cells_by_genes = false;
};

// Gaussian mixture with diagonal covariances, k-means++ start, EM. F is n x D row-major.
static void gmm_fit(const std::vector<double>& F, size_t n, size_t D, size_t K, uint64_t seed, int threads,
                    std::vector<double>& mean, std::vector<double>& var, std::vector<double>& wt, std::vector<float>& resp) {
    Rng rng(seed, 0x6A11);
    mean.assign(K * D, 0.0); var.assign(K * D, 1.0); wt.assign(K, 1.0 / (double)K); resp.assign(n * K, 0.f);
    std::vector<double> gv(D, 0.0), gm(D, 0.0);
    for (size_t i = 0; i < n; ++i) for (size_t j = 0; j < D; ++j) gm[j] += F[i * D + j];
    for (auto& v : gm) v /= (double)n;
    for (size_t i = 0; i < n; ++i) for (size_t j = 0; j < D; ++j) { double x = F[i * D + j] - gm[j]; gv[j] += x * x; }
    for (auto& v : gv) v = v / (double)std::max<size_t>(1, n - 1) + 1e-3;
    if (K == 1) { mean = gm; var = gv; std::fill(resp.begin(), resp.end(), 1.f); return; }
    std::vector<double> d2(n, 1e300);
    auto dist2 = [&](size_t i, size_t k) { double s = 0; for (size_t j = 0; j < D; ++j) { double x = F[i * D + j] - mean[k * D + j]; s += x * x; } return s; };
    size_t pick = rng.below((uint32_t)n);
    for (size_t k = 0; k < K; ++k) {
        std::copy(&F[pick * D], &F[pick * D] + D, &mean[k * D]);
        double tot = 0;
        for (size_t i = 0; i < n; ++i) { d2[i] = std::min(d2[i], dist2(i, k)); tot += d2[i]; }
        double u = rng.uniform() * tot; pick = 0;
        while (pick + 1 < n && u >= d2[pick]) { u -= d2[pick]; ++pick; }
    }
    std::vector<uint32_t> lab(n, 0);
    for (int it = 0; it < 8; ++it) {
        parallel_for(n, threads, 256, [&](size_t b, size_t e, int) {
            for (size_t i = b; i < e; ++i) { double best = 1e300; for (size_t k = 0; k < K; ++k) { double s = dist2(i, k); if (s < best) { best = s; lab[i] = (uint32_t)k; } } }
        });
        std::vector<double> sum(K * D, 0.0), cnt(K, 0.0);
        for (size_t i = 0; i < n; ++i) { cnt[lab[i]] += 1; for (size_t j = 0; j < D; ++j) sum[lab[i] * D + j] += F[i * D + j]; }
        for (size_t k = 0; k < K; ++k) if (cnt[k] > 0) for (size_t j = 0; j < D; ++j) mean[k * D + j] = sum[k * D + j] / cnt[k];
    }
    {
        std::vector<double> ss(K * D, 0.0), cnt(K, 0.0);
        for (size_t i = 0; i < n; ++i) { cnt[lab[i]] += 1; for (size_t j = 0; j < D; ++j) { double x = F[i * D + j] - mean[lab[i] * D + j]; ss[lab[i] * D + j] += x * x; } }
        for (size_t k = 0; k < K; ++k) { wt[k] = std::max(cnt[k], 0.5) / (double)n; for (size_t j = 0; j < D; ++j) var[k * D + j] = cnt[k] >= 3 ? ss[k * D + j] / cnt[k] + 1e-3 : gv[j]; }
    }
    std::vector<double> lw(K), lv(K);
    for (int it = 0; it < 40; ++it) {
        for (size_t k = 0; k < K; ++k) { lw[k] = std::log(std::max(wt[k], 1e-300)); double s = 0; for (size_t j = 0; j < D; ++j) s += std::log(var[k * D + j]); lv[k] = s; }
        parallel_for(n, threads, 128, [&](size_t b, size_t e, int) {
            std::vector<double> lp(K);
            for (size_t i = b; i < e; ++i) {
                double mx = -1e300;
                for (size_t k = 0; k < K; ++k) {
                    double s = 0; const double* m = &mean[k * D]; const double* v = &var[k * D]; const double* x = &F[i * D];
                    for (size_t j = 0; j < D; ++j) { double dd = x[j] - m[j]; s += dd * dd / v[j]; }
                    lp[k] = lw[k] - 0.5 * (s + lv[k]); mx = std::max(mx, lp[k]);
                }
                double tot = 0; for (size_t k = 0; k < K; ++k) { lp[k] = std::exp(lp[k] - mx); tot += lp[k]; }
                for (size_t k = 0; k < K; ++k) resp[i * K + k] = (float)(lp[k] / tot);
            }
        });
        std::vector<double> Nk(K, 0.0), sum(K * D, 0.0), ss(K * D, 0.0);
        for (size_t i = 0; i < n; ++i) for (size_t k = 0; k < K; ++k) { const double r = resp[i * K + k]; if (r < 1e-8) continue; Nk[k] += r; for (size_t j = 0; j < D; ++j) sum[k * D + j] += r * F[i * D + j]; }
        for (size_t k = 0; k < K; ++k) if (Nk[k] > 1e-6) for (size_t j = 0; j < D; ++j) mean[k * D + j] = sum[k * D + j] / Nk[k];
        for (size_t i = 0; i < n; ++i) for (size_t k = 0; k < K; ++k) { const double r = resp[i * K + k]; if (r < 1e-8) continue; for (size_t j = 0; j < D; ++j) { double x = F[i * D + j] - mean[k * D + j]; ss[k * D + j] += r * x * x; } }
        for (size_t k = 0; k < K; ++k) if (Nk[k] > 1e-6) { wt[k] = Nk[k] / (double)n; for (size_t j = 0; j < D; ++j) var[k * D + j] = ss[k * D + j] / Nk[k] + 1e-3; }
    }
}

static TypeModel fit_type(const Csr& X, const std::vector<uint32_t>& cells, const std::vector<int32_t>& samp, const std::vector<int32_t>& sample_cond,
                          size_t S, size_t C, const std::vector<uint32_t>& lib, const FitOpts& o, uint64_t seed) {
    TypeModel M; const size_t n = cells.size(), G = X.g; M.n = (uint32_t)n;
    const int TH = std::max(1, o.threads);
    // ---- baseline profile, condition and donor multipliers (gamma-Poisson posterior means), between-donor variance
    std::vector<double> tot(G, 0.0), ctot(C * G, 0.0), stot(S * G, 0.0), Ls(S, 0.0), Lc(C, 0.0); double Lall = 0;
    std::vector<double> zeros(G, (double)n), sy2(G, 0.0);
    M.ns.assign(S, 0);
    for (size_t j = 0; j < n; ++j) {
        const uint32_t c = cells[j]; const size_t s = (size_t)samp[c], cd = (size_t)sample_cond[s];
        M.ns[s]++; Ls[s] += lib[c]; Lc[cd] += lib[c]; Lall += lib[c];
        for (uint64_t k = X.indptr[c]; k < X.indptr[c + 1]; ++k) { const uint32_t g = X.idx[k]; const double v = X.val[k]; tot[g] += v; ctot[cd * G + g] += v; stot[s * G + g] += v; zeros[g] -= 1; sy2[g] += v * v; }
    }
    M.p.resize(G); for (size_t g = 0; g < G; ++g) M.p[g] = (float)(tot[g] / Lall);
    M.cond.assign(C * G, 1.f); M.donor.assign(S * G, 1.f); M.tau2.assign(G, 0.f);
    for (size_t cd = 0; cd < C; ++cd) {
        double nrm = 0;
        for (size_t g = 0; g < G; ++g) { const double r = (ctot[cd * G + g] + o.cond_prior) / (Lc[cd] * M.p[g] + o.cond_prior); M.cond[cd * G + g] = (float)r; nrm += M.p[g] * r; }
        for (size_t g = 0; g < G; ++g) M.cond[cd * G + g] = (float)(M.cond[cd * G + g] / nrm);
    }
    {   // between-donor variance of the log multiplier within a condition. Per gene: an unbiased estimate (sampling noise
        // removed, may be negative), then shrunk towards the trend over genes of similar expression in proportion to its precision.
        std::vector<double> num(G, 0.0), nzt(G, 0.0); double den = 0;
        for (size_t cd = 0; cd < C; ++cd) {
            std::vector<size_t> ds; for (size_t s = 0; s < S; ++s) if ((size_t)sample_cond[s] == cd && M.ns[s] >= 20) ds.push_back(s);
            if (ds.size() < 2) continue;
            den += (double)(ds.size() - 1);
            for (size_t g = 0; g < G; ++g) {
                double m = 0, nz = 0; std::vector<double> y(ds.size());
                for (size_t i = 0; i < ds.size(); ++i) { const size_t s = ds[i]; const double E = Ls[s] * M.p[g] * M.cond[cd * G + g]; y[i] = std::log((stot[s * G + g] + 0.5) / (E + 0.5)); m += y[i]; nz += 1.0 / (stot[s * G + g] + 0.5); }
                m /= (double)ds.size(); double ss = 0; for (double v : y) ss += (v - m) * (v - m);
                const double nv = nz * (double)(ds.size() - 1) / (double)ds.size();
                num[g] += ss - nv; nzt[g] += nv;
            }
        }
        if (den > 0) {
            std::vector<uint32_t> ord; for (uint32_t g = 0; g < G; ++g) if (tot[g] > 0) ord.push_back(g);
            std::sort(ord.begin(), ord.end(), [&](uint32_t a, uint32_t b) { return tot[a] > tot[b]; });
            const size_t bin = 200;
            for (size_t b0 = 0; b0 < ord.size(); b0 += bin) {
                const size_t b1 = std::min(ord.size(), b0 + bin); const double nb = (double)(b1 - b0);
                double m = 0; for (size_t i = b0; i < b1; ++i) m += std::min(2.0, std::max(-1.0, num[ord[i]] / den));
                m = std::max(m / nb, 0.0);
                double v = 0, nvm = 0;
                for (size_t i = b0; i < b1; ++i) { const uint32_t g = ord[i]; const double raw = std::min(2.0, std::max(-1.0, num[g] / den)), sv = nzt[g] / den; v += (raw - m) * (raw - m); nvm += 2.0 * (m + sv) * (m + sv) / den; }
                const double v0 = std::max(v / nb - nvm / nb, 0.0);
                for (size_t i = b0; i < b1; ++i) {
                    const uint32_t g = ord[i]; const double raw = std::min(2.0, std::max(-1.0, num[g] / den)), sv = nzt[g] / den, ev_ = 2.0 * (m + sv) * (m + sv) / den;
                    M.tau2[g] = (float)std::min(1.0, std::max(0.0, m + (v0 > 0 ? v0 / (v0 + ev_) : 0.0) * (raw - m)));
                }
            }
        }
    }
    // Donor multipliers relative to the condition: gamma-Poisson posterior mean with a weak prior. The prior is weak on purpose. With a handful of donors per condition, the condition effect
    // is itself estimated from those donors; shrinking each donor towards it while keeping the condition effect whole makes
    // the donors of a condition too alike relative to the difference between conditions, and tests on the simulated data
    // anti-conservative.
    for (size_t s = 0; s < S; ++s) {
        const size_t cd = (size_t)sample_cond[s]; double nrm = 0;
        for (size_t g = 0; g < G; ++g) {
            const double rc = M.cond[cd * G + g], r = rc * (stot[s * G + g] + o.donor_prior) / (Ls[s] * M.p[g] * rc + o.donor_prior);
            M.donor[s * G + g] = (float)r; nrm += M.p[g] * r;
        }
        for (size_t g = 0; g < G; ++g) M.donor[s * G + g] = (float)(M.donor[s * G + g] / nrm);
    }
    std::vector<float> base(S * G);
    for (size_t s = 0; s < S; ++s) for (size_t g = 0; g < G; ++g) base[s * G + g] = M.p[g] * M.donor[s * G + g];

    // ---- latent space: Pearson residuals of the most expressed genes, randomized SVD, components above the noise edge
    std::vector<uint32_t> top; for (uint32_t g = 0; g < G; ++g) if (tot[g] > 0) top.push_back(g);
    const size_t Gt = std::min<size_t>((size_t)o.n_genes, top.size());
    size_t d = 0; std::vector<float> scores; std::vector<double> ev; double noise = 1.0;
    const float clip = (float)std::sqrt((double)n), it = (float)(1.0 / o.theta);
    if (n >= o.min_cells && Gt >= 50) {
        std::nth_element(top.begin(), top.begin() + (long)Gt - 1, top.end(), [&](uint32_t a, uint32_t b) { return tot[a] > tot[b]; });
        top.resize(Gt); std::sort(top.begin(), top.end());
        std::vector<int32_t> col(G, -1); for (size_t c = 0; c < Gt; ++c) col[top[c]] = (int32_t)c;
        std::vector<float> R(n * Gt);
        parallel_for(n, TH, 64, [&](size_t b, size_t e, int) {
            for (size_t j = b; j < e; ++j) {
                const uint32_t c = cells[j]; const float L = (float)lib[c]; const float* bs = &base[(size_t)samp[c] * G]; float* row = &R[j * Gt];
                for (size_t q = 0; q < Gt; ++q) { const float m = L * bs[top[q]]; row[q] = m > 0 ? -std::sqrt(m / (1.f + m * it)) : 0.f; }
                for (uint64_t k = X.indptr[c]; k < X.indptr[c + 1]; ++k) {
                    const int32_t q = col[X.idx[k]]; if (q < 0) continue;
                    const float m = L * bs[X.idx[k]]; const float r = ((float)X.val[k] - m) / std::sqrt(m + m * m * it);
                    row[q] = std::min(clip, std::max(-clip, r));
                }
            }
        });
        std::vector<double> mean(Gt, 0.0), var(Gt, 0.0);
        for (size_t j = 0; j < n; ++j) { const float* row = &R[j * Gt]; for (size_t q = 0; q < Gt; ++q) mean[q] += row[q]; }
        for (auto& m : mean) m /= (double)n;
        parallel_for(n, TH, 256, [&](size_t b, size_t e, int) { for (size_t j = b; j < e; ++j) { float* row = &R[j * Gt]; for (size_t q = 0; q < Gt; ++q) row[q] -= (float)mean[q]; } });
        for (size_t j = 0; j < n; ++j) { const float* row = &R[j * Gt]; for (size_t q = 0; q < Gt; ++q) var[q] += (double)row[q] * row[q]; }
        for (auto& v : var) v /= (double)(n - 1);
        std::vector<double> vs = var; std::nth_element(vs.begin(), vs.begin() + (long)(Gt / 2), vs.end()); noise = vs[Gt / 2];
        const double gam = (double)Gt / (double)n, edge = noise * std::pow(1.0 + std::sqrt(gam), 2.0);
        const size_t r = std::min<size_t>((size_t)(o.d_max + o.svd_extra), std::min(n - 1, Gt));
        Rng rng(seed, 0x51ED);
        std::vector<float> Zm(Gt * r), Y(n * r);
        for (auto& z : Zm) z = (float)rng.normal();
        auto mulRZ = [&] {
            parallel_for(n, TH, 32, [&](size_t b, size_t e, int) {
                std::vector<float> acc(r);
                for (size_t j = b; j < e; ++j) {
                    std::fill(acc.begin(), acc.end(), 0.f); const float* row = &R[j * Gt];
                    for (size_t q = 0; q < Gt; ++q) { const float x = row[q]; const float* z = &Zm[q * r]; for (size_t k = 0; k < r; ++k) acc[k] += x * z[k]; }
                    std::copy(acc.begin(), acc.end(), &Y[j * r]);
                }
            });
        };
        auto mulRtY = [&] {
            std::vector<std::vector<float>> part((size_t)TH, std::vector<float>(Gt * r, 0.f));
            parallel_for(n, TH, 32, [&](size_t b, size_t e, int t) {
                float* acc = part[(size_t)t].data();
                for (size_t j = b; j < e; ++j) { const float* row = &R[j * Gt]; const float* y = &Y[j * r]; for (size_t q = 0; q < Gt; ++q) { const float x = row[q]; float* z = &acc[q * r]; for (size_t k = 0; k < r; ++k) z[k] += x * y[k]; } }
            });
            std::fill(Zm.begin(), Zm.end(), 0.f);
            for (auto& pt : part) for (size_t i = 0; i < Zm.size(); ++i) Zm[i] += pt[i];
        };
        mulRZ();
        for (int pass = 0; pass < o.svd_passes; ++pass) { orthonormalize(Y, n, r); mulRtY(); orthonormalize(Zm, Gt, r); mulRZ(); }
        orthonormalize(Y, n, r); mulRtY();
        std::vector<double> Cm(r * r, 0.0), W;
        for (size_t q = 0; q < Gt; ++q) { const float* z = &Zm[q * r]; for (size_t a = 0; a < r; ++a) for (size_t b2 = a; b2 < r; ++b2) Cm[a * r + b2] += (double)z[a] * z[b2]; }
        for (size_t a = 0; a < r; ++a) for (size_t b2 = 0; b2 < a; ++b2) Cm[a * r + b2] = Cm[b2 * r + a];
        jacobi_eigen(Cm, r, ev, W);
        while (d < (size_t)o.d_max && d < r && ev[d] / (double)(n - 1) > o.margin * edge) ++d;
        M.lam.resize(d); M.S.resize(d);
        for (size_t k = 0; k < d; ++k) {      // population spike from the sample eigenvalue (in noise units): lam' = l (1 + gam / (l - 1))
            const double lam = ev[k] / (double)(n - 1), lp = lam / noise, bq = lp + 1 - gam, ell = (bq + std::sqrt(std::max(bq * bq - 4 * lp, 0.0))) / 2;
            M.lam[k] = (float)lam; M.S[k] = (float)std::max((ell - 1) * noise, 0.0);
        }
        scores.assign(n * d, 0.f);
        parallel_for(n, TH, 256, [&](size_t b, size_t e, int) {
            for (size_t j = b; j < e; ++j) { const float* y = &Y[j * r];
                for (size_t k = 0; k < d; ++k) { double s = 0; for (size_t a = 0; a < r; ++a) s += y[a] * W[a * r + k]; scores[j * d + k] = (float)(s * std::sqrt(std::max(ev[k], 0.0))); } }
        });
    }
    M.d = (int)d;

    // ---- centre and loadings of every gene: regression of its residuals on the latent scores
    M.c.assign(G, 0.f); M.V.assign(d * G, 0.f);
    {
        std::vector<std::vector<double>> cacc((size_t)TH, std::vector<double>(G, 0.0));
        std::vector<std::vector<float>> vacc((size_t)TH, std::vector<float>(d * G, 0.f));
        parallel_for(n, TH, 32, [&](size_t b, size_t e, int th) {
            std::vector<float> r0(G); double* ca = cacc[(size_t)th].data(); float* va = vacc[(size_t)th].data();
            for (size_t j = b; j < e; ++j) {
                const uint32_t c = cells[j]; const float L = (float)lib[c]; const float* bs = &base[(size_t)samp[c] * G];
                for (size_t g = 0; g < G; ++g) { const float m = L * bs[g]; r0[g] = -std::sqrt(m / (1.f + m * it)); }
                for (size_t g = 0; g < G; ++g) ca[g] += r0[g];
                const float* sc = d ? &scores[j * d] : nullptr;
                for (size_t k = 0; k < d; ++k) { const float zk = sc[k]; float* v = va + k * G; for (size_t g = 0; g < G; ++g) v[g] += zk * r0[g]; }
                for (uint64_t q = X.indptr[c]; q < X.indptr[c + 1]; ++q) {
                    const uint32_t g = X.idx[q]; const float m = L * bs[g];
                    const float r = std::min(clip, std::max(-clip, ((float)X.val[q] - m) / std::sqrt(m + m * m * it))), dl = r - r0[g];
                    ca[g] += dl; for (size_t k = 0; k < d; ++k) va[k * G + g] += sc[k] * dl;
                }
            }
        });
        for (size_t g = 0; g < G; ++g) { double s = 0; for (int th = 0; th < TH; ++th) s += cacc[(size_t)th][g]; M.c[g] = (float)(s / (double)n); }
        for (size_t k = 0; k < d; ++k) for (size_t g = 0; g < G; ++g) { double s = 0; for (int th = 0; th < TH; ++th) s += vacc[(size_t)th][k * G + g]; M.V[k * G + g] = (float)(s / std::max(ev[k], 1e-30)); }
    }

    // ---- density of cell states over (standardised latent scores, log library size)
    const size_t D = d + 1;
    {
        double lm = 0, l2 = 0; for (size_t j = 0; j < n; ++j) { const double l = std::log((double)lib[cells[j]]); lm += l; l2 += l * l; }
        lm /= (double)n; M.lm = (float)lm; M.lsd = (float)std::sqrt(std::max(l2 / (double)n - lm * lm, 1e-6));
    }
    M.kde = o.kde ? 1 : 0;
    if (o.kde) {         // kernel density estimate: the fitted latent positions themselves, smoothed when a cell is drawn
        M.K = (int)n; M.at.resize(n * D); M.at_sample.resize(n); M.slm.assign(S, M.lm); M.slsd.assign(S, 0.3f);
        std::vector<double> a1(S, 0.0), a2(S, 0.0);
        for (size_t j = 0; j < n; ++j) {
            const size_t s = (size_t)samp[cells[j]]; const double l = std::log((double)lib[cells[j]]);
            for (size_t k = 0; k < d; ++k) M.at[j * D + k] = (float)(scores[j * d + k] / std::sqrt((double)M.lam[k]));
            M.at[j * D + d] = (float)l; M.at_sample[j] = (uint32_t)s; a1[s] += l; a2[s] += l * l;
        }
        for (size_t s = 0; s < S; ++s) if (M.ns[s]) { const double m = a1[s] / M.ns[s]; M.slm[s] = (float)m; if (M.ns[s] > 1) M.slsd[s] = (float)std::sqrt(std::max(a2[s] / M.ns[s] - m * m, 0.0)); }
    } else {             // Gaussian mixture, fitted to the noisy scores; the sampling-noise variance of each axis is then subtracted
        std::vector<double> F(n * D);
        for (size_t j = 0; j < n; ++j) {
            for (size_t k = 0; k < d; ++k) F[j * D + k] = scores[j * d + k] / std::sqrt((double)M.lam[k]);
            F[j * D + d] = (std::log((double)lib[cells[j]]) - M.lm) / M.lsd;
        }
        const size_t K = (size_t)std::max(1.0, std::min((double)o.kmax, std::floor((double)n / o.cpc)));
        std::vector<double> mean, var, wt; std::vector<float> resp;
        gmm_fit(F, n, D, K, seed, TH, mean, var, wt, resp);
        M.K = (int)K; M.gm_mean.resize(K * D); M.gm_sd.resize(K * D);
        for (size_t k = 0; k < K; ++k) for (size_t j = 0; j < D; ++j) {
            const double nv = j < d ? ((double)M.lam[j] - (double)M.S[j]) / (double)M.lam[j] : 0.0;      // sampling-noise share of this axis
            const double v = std::max(var[k * D + j] - nv, o.vfloor * var[k * D + j]);
            M.gm_mean[k * D + j] = (float)mean[k * D + j]; M.gm_sd[k * D + j] = (float)std::sqrt(v);
        }
        std::vector<double> ws(S * K, 0.0), wc(C * K, 0.0), ncnd(C, 0.0);
        for (size_t j = 0; j < n; ++j) { const size_t s = (size_t)samp[cells[j]], cd = (size_t)sample_cond[s]; ncnd[cd] += 1; for (size_t k = 0; k < K; ++k) { ws[s * K + k] += resp[j * K + k]; wc[cd * K + k] += resp[j * K + k]; } }
        M.gm_w.resize(S * K); M.gm_wc.resize(C * K);
        for (size_t cd = 0; cd < C; ++cd) for (size_t k = 0; k < K; ++k) M.gm_wc[cd * K + k] = (float)((wc[cd * K + k] + o.wprior * wt[k]) / (ncnd[cd] + o.wprior));
        for (size_t s = 0; s < S; ++s) for (size_t k = 0; k < K; ++k)
            M.gm_w[s * K + k] = (float)((ws[s * K + k] + o.wprior * M.gm_wc[(size_t)sample_cond[s] * K + k]) / ((double)M.ns[s] + o.wprior));
    }
    M.finalize();

    // ---- gene noise: gamma CV^2 at which the model's expected zero fraction of the gene equals the observed one
    M.phi.assign(G, 0.f);
    {
        const std::vector<double> grid = {0.0, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0, 100.0}; const size_t NG = grid.size(), nc = o.n_cal;
        std::vector<double> cum(S, 0.0); double acc = 0; for (size_t s = 0; s < S; ++s) { acc += M.ns[s]; cum[s] = acc; }
        std::vector<StateDist> sd(S); for (size_t s = 0; s < S; ++s) if (M.ns[s]) sd[s] = state_dist_sample(M, s);
        std::vector<std::vector<double>> Zs((size_t)TH, std::vector<double>(NG * G, 0.0)), m1s((size_t)TH, std::vector<double>(G, 0.0)), m2s((size_t)TH, std::vector<double>(G, 0.0));
        parallel_for(nc, TH, 8, [&](size_t b, size_t e, int th) {
            std::vector<float> r(G), mu(G), z(std::max<size_t>(d, 1)); double* Z = Zs[(size_t)th].data(); double* a1 = m1s[(size_t)th].data(); double* a2 = m2s[(size_t)th].data();
            for (size_t i = b; i < e; ++i) {
                Rng rng(seed, 0xCA1B0000ULL + i);
                const double u = rng.uniform() * acc; size_t s = 0; while (s + 1 < S && u >= cum[s]) ++s;
                double L; draw_state(M, sd[s].pick(rng), rng, 1.0, o.h, z.data(), L);
                cell_means(M, &base[s * G], z.data(), L, o.theta, o.floor, r.data(), mu.data());
                for (size_t g = 0; g < G; ++g) {
                    const double v = mu[g]; a1[g] += v; a2[g] += v * v;
                    if (v < 1e-4) { for (size_t k = 0; k < NG; ++k) Z[k * G + g] += 1.0 - v; continue; }
                    Z[g] += std::exp(-v);
                    for (size_t k = 1; k < NG; ++k) Z[k * G + g] += std::exp(-std::log1p(grid[k] * v) / grid[k]);
                }
            }
        });
        for (size_t g = 0; g < G; ++g) {
            double m1 = 0, m2 = 0; std::vector<double> zp(NG, 0.0);
            for (int th = 0; th < TH; ++th) { m1 += m1s[(size_t)th][g]; m2 += m2s[(size_t)th][g]; for (size_t k = 0; k < NG; ++k) zp[k] += Zs[(size_t)th][k * G + g]; }
            m1 /= (double)nc; m2 /= (double)nc; for (auto& v : zp) v /= (double)nc;
            const double zobs = zeros[g] / (double)n, mean_x = tot[g] / (double)n, var_x = sy2[g] / (double)n - mean_x * mean_x;
            double phi = 0.0;
            if (zp[0] < 0.02) phi = m2 > 0 ? (var_x - m1 - (m2 - m1 * m1)) / m2 : 0.0;
            else if (zobs > zp[0]) {
                phi = grid[NG - 1];
                for (size_t k = 1; k < NG; ++k) if (zp[k] >= zobs) { phi = grid[k - 1] + (grid[k] - grid[k - 1]) * (zobs - zp[k - 1]) / std::max(zp[k] - zp[k - 1], 1e-12); break; }
            }
            M.phi[g] = (float)(std::min(grid[NG - 1], std::max(0.0, phi)) * o.phi_scale);
        }
    }
    return M;
}

static int run_fit(FitOpts o) {
    if (o.threads <= 0) o.threads = (int)std::max(1u, std::thread::hardware_concurrency());
    const double t0 = now_sec();
    Model M; M.theta = o.theta; M.floor = o.floor; M.control = o.control; M.bandwidth = o.h;
    M.genes = read_lines(o.in + "/var.tsv", true);
    Csr X = read_counts(o.in, M.genes.size(), o.mtx_cells_by_genes);
    Table obs = read_tsv(o.in + "/obs.tsv");
    if (obs.rows() != X.n) die("obs.tsv has " + std::to_string(obs.rows()) + " rows but the matrix has " + std::to_string(X.n) + " cells");
    Factor type(obs.col(o.col_type)), sample(obs.col(o.col_sample));
    Factor cond = o.col_cond.empty() ? Factor(std::vector<std::string>(X.n, "all")) : Factor(obs.col(o.col_cond));
    M.types = type.levels; M.samples = sample.levels; M.conds = cond.levels;
    const size_t n = X.n, S = M.samples.size(), C = M.conds.size(), T = M.types.size();
    if (!o.col_cond.empty()) { if (o.control.empty()) die("--condition needs --control <label>"); if (cond.level(o.control) < 0) die("control condition '" + o.control + "' not found"); }
    else M.control = "all";
    M.sample_cond.assign(S, -1);
    for (size_t j = 0; j < n; ++j) {
        int32_t& sc = M.sample_cond[(size_t)sample.code[j]];
        if (sc >= 0 && sc != cond.code[j]) die("sample '" + M.samples[(size_t)sample.code[j]] + "' spans more than one condition");
        sc = cond.code[j];
    }
    std::vector<uint32_t> lib(n, 0);
    for (size_t j = 0; j < n; ++j) { uint64_t s = 0; for (uint64_t k = X.indptr[j]; k < X.indptr[j + 1]; ++k) s += X.val[k]; if (s == 0) die("cell " + std::to_string(j) + " has zero counts"); lib[j] = (uint32_t)s; }
    std::fprintf(stderr, "[fit] %zu cells x %zu genes, %zu cell types, %zu samples, %zu conditions (read in %.1fs)\n", n, X.g, T, S, C, now_sec() - t0);
    std::vector<std::vector<uint32_t>> by_type(T);
    for (size_t j = 0; j < n; ++j) by_type[(size_t)type.code[j]].push_back((uint32_t)j);
    for (size_t t = 0; t < T; ++t) {
        const double t1 = now_sec();
        TypeModel tm = fit_type(X, by_type[t], sample.code, M.sample_cond, S, C, lib, o, o.seed + 1000 * t);
        tm.name = M.types[t];
        std::fprintf(stderr, "[fit] %-24s %6zu cells, %2d latent axes, %.1fs\n", tm.name.c_str(), by_type[t].size(), tm.d, now_sec() - t1);
        M.T.push_back(std::move(tm));
    }
    save_model(M, o.out);
    std::fprintf(stderr, "[fit] model written to %s (total %.1fs)\n", o.out.c_str(), now_sec() - t0);
    return 0;
}
