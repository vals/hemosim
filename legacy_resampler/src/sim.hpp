// hemosim simulate: neighbourhood thinning with optional planted effects.
#pragma once
#include "fit.hpp"

struct SimOpts {
    std::string model, out, design = "replicate", treatment, effects = "estimated", control;
    size_t n_cells = 0, donors = 3, cells_per_donor = 2000;
    int threads = 0;
    double depth = 1.0, effect_scale = 1.0, donor_sd = 1.0, min_log2fc = 0.0;
    bool paired = false, write_mtx = false;
    bool exclusive = true;       // each real molecule goes to at most one simulated cell (while demand allows)
    double balance = 12.0;       // exclusive mode: how strongly less-used neighbours are preferred
    uint64_t seed = 1;
};

struct SimCell { uint32_t anchor; int32_t mult; uint32_t donor; };

struct Scratch {
    std::vector<uint32_t> acc, stamp; std::vector<uint64_t> bits; std::vector<float> gval, tf, tbuf; uint32_t epoch = 0;
    explicit Scratch(size_t g) : acc(g, 0), stamp(g, 0), bits((g + 63) / 64, 0), gval(g, 1.f), tf(g, 1.f), tbuf(g, 0.f) {}
};

// Inverse-CDF tables for the mean-one gamma multipliers, one per dispersion level, so a
// draw is a single table lookup.
struct GammaTables {
    static const int Q = 1024;
    std::vector<float> tab;
    GammaTables() : tab((size_t)(PHI_LEVELS + 1) * Q, 1.f) {
        const int reps = 64;
        std::vector<double> x((size_t)Q * reps);
        for (int l = 1; l <= PHI_LEVELS; ++l) {
            const double phi = phi_of_level(l);
            Rng rng(0x6A77A, (uint64_t)l);
            for (auto& v : x) v = rng.gamma(1.0 / phi) * phi;
            std::sort(x.begin(), x.end());
            double total = 0;
            for (int q = 0; q < Q; ++q) {
                double m = 0;
                for (int r = 0; r < reps; ++r) m += x[(size_t)q * reps + (size_t)r];
                tab[(size_t)l * Q + (size_t)q] = (float)(m / reps); total += m / reps;
            }
            for (int q = 0; q < Q; ++q) tab[(size_t)l * Q + (size_t)q] = (float)(tab[(size_t)l * Q + (size_t)q] * Q / total);
        }
    }
};

static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL; x ^= x >> 27; x *= 0x94d049bb133111ebULL; x ^= x >> 31; return x;
}

// One simulated cell. Each neighbour's UMIs are kept with probability
//   w_n * L_target / L_n * mult[gene] * g[gene]
// where mult carries planted donor and treatment effects and g is the cell's residual
// gamma multiplier for that gene. Below 1 this is binomial thinning (exact Poisson
// sampling at the new depth); above 1 it falls back to Poisson resampling.
//
// With `off` (exclusive mode) the keep decision for a molecule is not an independent draw:
// every molecule of the reference has one fixed pseudo-random position on a circle, and each
// simulated cell that uses a source cell keeps the molecules in its own arc of that circle
// (start off[i], length = keep probability). Arcs of different simulated cells do not overlap
// until a source cell's molecules are used up, so two simulated cells built from the same
// real cell share its expression state but not its molecules: by Poisson splitting their
// sampling noise is independent. Each cell's own distribution is unchanged (binomial thinning).
static inline void sim_cell(const Model& M, const SimOpts& o, const GammaTables& GT, const SimCell& sc, const float* mult, uint64_t stream,
                            Scratch& S, std::vector<uint32_t>& oi, std::vector<uint32_t>& ov,
                            const uint32_t* off = nullptr, const uint32_t* pcell = nullptr, const float* pw = nullptr, size_t pm = 0) {
    Rng rng(o.seed, stream);
    const size_t a = sc.anchor;
    Blend B;
    if (off) { B.m = pm; for (size_t i = 0; i < pm; ++i) { B.cell[i] = pcell[i]; B.w[i] = pw[i]; } }   // planned blend
    else draw_blend(M, a, rng, B);
    double pscale = 1.0;
    const bool tilt = compute_tilt(M, a, B, S.tf.data(), S.tbuf.data(), pscale);
    const float* tf = S.tf.data(); const bool plain = !mult && !tilt;
    const double Lt = (double)M.lib[a] * o.depth * pscale;
    uint32_t* acc = S.acc.data(); uint64_t* bits = S.bits.data();
    const uint8_t* lev = &M.phi_level[(size_t)M.type.code[a] * M.X.g];
    if (++S.epoch == 0) { std::fill(S.stamp.begin(), S.stamp.end(), 0u); S.epoch = 1; }
    const uint32_t epoch = S.epoch; uint32_t* stamp = S.stamp.data(); float* gval = S.gval.data();
    for (size_t i = 0; i < B.m; ++i) {
        const uint32_t c = B.cell[i];
        const double p = B.w[i] * Lt / (double)M.lib[c];
        if (p <= 0) continue;
        const uint64_t b = M.X.indptr[c], e = M.X.indptr[c + 1];
        const uint32_t* idx = &M.X.idx[b]; const uint32_t* val = &M.X.val[b];
        const size_t len = (size_t)(e - b);
        const uint64_t thr = p < 1.0 ? (uint64_t)(p * 4294967296.0) : 0;
        uint64_t r = 0; int have = 0;
        if (off) {
            const uint64_t hk = o.seed * 0x9E3779B97F4A7C15ULL + 0x5851F42D4C957F2DULL + b;
            const uint32_t o32 = off[i], thr0 = (uint32_t)thr;
            for (size_t k = 0; k < len; ++k) {
                const uint32_t g = idx[k], v = val[k]; const uint8_t L = lev[g];
                uint32_t y;
                if (v == 1 && plain && p < 1.0 && (L == 0 || L == ATOMIC)) {
                    y = ((uint32_t)(mix64(hk + k) >> 32) - o32) < thr0;
                } else {
                    double q = mult ? p * mult[g] : p;
                    if (tilt) q *= tf[g];
                    if (L && L != ATOMIC) {
                        if (stamp[g] != epoch) { stamp[g] = epoch; gval[g] = GT.tab[(size_t)L * GammaTables::Q + (size_t)(rng.next() >> 54)]; }
                        q *= gval[g];
                    }
                    if (q >= 1.0) y = rng.poisson(v * q);
                    else {
                        const uint32_t tq = (uint32_t)(q * 4294967296.0);
                        uint64_t h = mix64(hk + k);
                        if (v == 1 || L == ATOMIC) y = (((uint32_t)(h >> 32) - o32) < tq) ? v : 0u;
                        else if (v <= 32) {
                            y = ((uint32_t)(h >> 32) - o32) < tq;
                            for (uint32_t u = 1; u < v; ++u) { h = mix64(h + 0x9E3779B97F4A7C15ULL); y += ((uint32_t)(h >> 32) - o32) < tq; }
                        } else y = rng.binomial(v, q);      // large counts: sampling noise is negligible next to the signal
                    }
                }
                if (y) { acc[g] += y; bits[g >> 6] |= 1ULL << (g & 63); }
            }
            continue;
        }
        for (size_t k = 0; k < len; ++k) {
            const uint32_t g = idx[k]; const uint8_t L = lev[g];
            uint32_t y;
            if (val[k] == 1 && plain && p < 1.0 && (L == 0 || L == ATOMIC)) {     // fast path: one 32-bit compare
                if (!have) { r = rng.next(); have = 2; }
                y = ((r & 0xFFFFFFFFULL) < thr); r >>= 32; --have;
            } else if (L == ATOMIC) {                    // sparse gene: keep or drop the whole entry
                double q = mult ? p * mult[g] : p;
                if (tilt) q *= tf[g];
                y = q < 1.0 ? (rng.uniform() < q ? val[k] : 0u) : rng.poisson(val[k] * q);
            } else if (!L && plain && p < 1.0) {
                y = rng.binomial(val[k], p);
            } else {
                double q = mult ? p * mult[g] : p;
                if (tilt) q *= tf[g];
                if (L) {
                    if (stamp[g] != epoch) { stamp[g] = epoch; gval[g] = GT.tab[(size_t)L * GammaTables::Q + (size_t)(rng.next() >> 54)]; }
                    q *= gval[g];
                }
                y = q < 1.0 ? rng.binomial(val[k], q) : rng.poisson(val[k] * q);
            }
            if (y) { acc[g] += y; bits[g >> 6] |= 1ULL << (g & 63); }
        }
    }
    if (tilt) reset_tilt(M, a, S.tf.data());
    const size_t W = S.bits.size();
    for (size_t wd = 0; wd < W; ++wd) {
        uint64_t x = bits[wd];
        if (!x) continue;
        bits[wd] = 0;
        while (x) {
            const uint32_t g = (uint32_t)(wd * 64 + (size_t)__builtin_ctzll(x));
            x &= x - 1;
            oi.push_back(g); ov.push_back(acc[g]); acc[g] = 0;
        }
    }
}

static int run_simulate(SimOpts o) {
    if (o.threads <= 0) o.threads = (int)std::max(1u, std::thread::hardware_concurrency());
    double t0 = now_sec();
    Model M = load_model(o.model);
    const size_t n = M.X.n, G = M.X.g, T = M.type.levels.size(), S = M.sample.levels.size();
    const GammaTables GT;
    double t_load = now_sec() - t0;
    std::vector<std::vector<uint32_t>> by_sample(S), by_ts(T * S);
    for (size_t j = 0; j < n; ++j) {
        by_sample[(size_t)M.sample.code[j]].push_back((uint32_t)j);
        by_ts[(size_t)M.type.code[j] * S + (size_t)M.sample.code[j]].push_back((uint32_t)j);
    }
    Rng rng(o.seed, 0xFEEDFACEULL);
    std::vector<SimCell> cells; std::vector<std::string> donor_name, donor_cond, donor_base;
    std::vector<std::vector<float>> mults;
    std::string cmd = "mkdir -p '" + o.out + "'";
    if (std::system(cmd.c_str()) != 0) die("cannot create " + o.out);

    if (o.design == "replicate") {
        // Same samples as the reference; cells allocated in proportion to sample size.
        size_t N = o.n_cells ? o.n_cells : n, given = 0;
        for (size_t s = 0; s < S; ++s) {
            size_t ns = s + 1 == S ? N - given : (size_t)std::llround((double)N * (double)by_sample[s].size() / (double)n);
            ns = std::min(ns, N - given); given += ns;
            donor_name.push_back(M.sample.levels[s]); donor_base.push_back(M.sample.levels[s]);
            donor_cond.push_back(M.cond.levels.empty() ? "NA" : M.cond.levels[(size_t)M.sample_cond[s]]);
            std::vector<uint32_t> pool = by_sample[s];
            for (size_t i = 0; i < ns; ++i) {          // without replacement until the sample is exhausted
                size_t pos = i % pool.size();
                if (pos == 0) for (size_t k = pool.size(); k > 1; --k) std::swap(pool[k - 1], pool[rng.below((uint32_t)k)]);
                cells.push_back({pool[pos], -1, (uint32_t)s});
            }
        }
    } else if (o.design == "planted") {
        if (!M.has_effects) die("planted design needs a model fitted with --condition and --control");
        const int ctrl = M.cond.level(o.control.empty() ? M.control : o.control);
        if (ctrl < 0) die("control condition not found in model");
        std::vector<size_t> base;
        for (size_t s = 0; s < S; ++s) if (M.sample_cond[s] == ctrl) base.push_back(s);
        if (base.empty()) die("no control samples in model");
        // ---- treatment effect per cell type and gene (natural log), with its ground truth
        std::vector<float> delta(T * G, 0.f); std::vector<double> comp(T, 0.0);
        if (o.effects != "none") {
            if (o.effects.rfind("file:", 0) == 0) {
                Table tb = read_tsv(o.effects.substr(5));
                std::map<std::string, uint32_t> gi;
                for (uint32_t g = 0; g < G; ++g) gi[M.genes[g]] = g;
                const auto& ct = tb.col("cell_type"); const auto& gn = tb.col("gene"); const auto& lf = tb.col("log2fc");
                for (size_t i = 0; i < tb.rows(); ++i) {
                    int t = M.type.level(ct[i]); auto it = gi.find(gn[i]);
                    if (t >= 0 && it != gi.end()) delta[(size_t)t * G + it->second] = (float)(std::stod(lf[i]) * 0.6931471805599453);
                }
            } else {
                const int trt = M.cond.level(o.treatment);
                if (trt < 0 || trt == ctrl) die("--treatment must name a non-control condition present in the model");
                delta = M.logfc[(size_t)trt]; comp = M.comp[(size_t)trt];
                if (o.effects == "shuffled") {
                    // Move each gene's whole cross-cell-type effect profile to another gene of similar
                    // expression: realistic sizes and sharing, but a new, known set of affected genes.
                    std::vector<double> mean(G, 0.0);
                    for (size_t t = 0; t < T; ++t) for (size_t g = 0; g < G; ++g) mean[g] += M.rho_type[t * G + g];
                    std::vector<uint32_t> ord(G);
                    for (uint32_t g = 0; g < G; ++g) ord[g] = g;
                    std::sort(ord.begin(), ord.end(), [&](uint32_t x, uint32_t y) { return mean[x] < mean[y]; });
                    std::vector<float> d2(T * G, 0.f);
                    const size_t nb = 50;
                    for (size_t b = 0; b < nb; ++b) {
                        size_t lo = b * G / nb, hi = (b + 1) * G / nb;
                        std::vector<uint32_t> src(ord.begin() + (long)lo, ord.begin() + (long)hi), dst = src;
                        for (size_t k = dst.size(); k > 1; --k) std::swap(dst[k - 1], dst[rng.below((uint32_t)k)]);
                        for (size_t i = 0; i < src.size(); ++i) for (size_t t = 0; t < T; ++t) d2[t * G + dst[i]] = delta[t * G + src[i]];
                    }
                    delta.swap(d2);
                } else if (o.effects != "estimated") die("--effects must be estimated, shuffled, none or file:<tsv>");
            }
            for (auto& d : delta) { d = (float)(d * o.effect_scale); if (std::fabs(d) < o.min_log2fc * 0.6931471805599453) d = 0.f; }
            for (auto& c : comp) c *= o.effect_scale;
        }
        // relative-expression truth: counts are compositional, so subtract the shift in total output
        std::vector<double> cshift(T, 0.0);
        for (size_t t = 0; t < T; ++t) {
            double s = 0;
            for (size_t g = 0; g < G; ++g) s += (double)M.rho_type[t * G + g] * std::exp((double)delta[t * G + g]);
            cshift[t] = s > 0 ? std::log(s) : 0.0;
        }
        {
            std::ofstream tr(o.out + "/truth.tsv");
            // log2fc_planted: change relative to unaffected genes. log2fc_relative: change in the gene's
            // share of all counts (the planted value minus the cell type's shift in total output).
            tr << "cell_type\tgene\tlog2fc_planted\tlog2fc_relative\n";
            for (size_t t = 0; t < T; ++t) for (size_t g = 0; g < G; ++g) if (delta[t * G + g] != 0)
                tr << M.type.levels[t] << '\t' << M.genes[g] << '\t' << delta[t * G + g] / 0.6931471805599453 << '\t'
                   << (delta[t * G + g] - cshift[t]) / 0.6931471805599453 << '\n';
            std::ofstream tc(o.out + "/truth_composition.tsv");
            tc << "cell_type\tlog_shift\n";
            for (size_t t = 0; t < T; ++t) tc << M.type.levels[t] << '\t' << comp[t] << '\n';
        }
        // ---- virtual donors: a real control sample plus a fresh donor effect per cell type and gene
        const double donor_var = o.donor_sd * o.donor_sd / (double)std::max<size_t>(1, base.size());
        std::vector<size_t> perm = base;
        for (size_t k = perm.size(); k > 1; --k) std::swap(perm[k - 1], perm[rng.below((uint32_t)k)]);
        std::vector<uint64_t> donor_seed;
        for (int arm = 0; arm < 2; ++arm)
            for (size_t v = 0; v < o.donors; ++v) {
                size_t bs = perm[(o.paired ? v : v + (size_t)arm * o.donors) % perm.size()];
                donor_name.push_back(std::string(arm ? "trt" : "ctrl") + "_d" + std::to_string(v + 1));
                donor_cond.push_back(arm ? "treatment" : "control"); donor_base.push_back(M.sample.levels[bs]);
                donor_seed.push_back(o.paired ? 1000 + v : 1000 + v + (size_t)arm * o.donors);
                const uint32_t did = (uint32_t)donor_name.size() - 1;
                std::vector<double> wt(T);
                double ws = 0;
                for (size_t t = 0; t < T; ++t) { wt[t] = (double)by_ts[t * S + bs].size() * std::exp(arm ? comp[t] : 0.0); ws += wt[t]; }
                for (size_t i = 0; i < o.cells_per_donor; ++i) {
                    double u = rng.uniform() * ws; size_t t = 0;
                    while (t + 1 < T && u >= wt[t]) { u -= wt[t]; ++t; }
                    while (by_ts[t * S + bs].empty()) t = (t + 1) % T;
                    const auto& pool = by_ts[t * S + bs];
                    cells.push_back({pool[rng.below((uint32_t)pool.size())], (int32_t)(did * T + t), did});
                }
            }
        mults.assign(donor_name.size() * T, {});
        parallel_for(donor_name.size() * T, o.threads, 1, [&](size_t b, size_t e, int) {
            for (size_t id = b; id < e; ++id) {
                const size_t did = id / T, t = id % T; const bool arm = donor_cond[did] == "treatment";
                Rng dr(o.seed, 0xD0000000ULL + donor_seed[did] * 131 + t);
                std::vector<float>& mu = mults[id]; mu.resize(G);
                double s = 0;
                for (size_t g = 0; g < G; ++g) {
                    double eta = (arm ? (double)delta[t * G + g] : 0.0) + std::sqrt(donor_var * (double)M.tau2[t * G + g]) * dr.normal();
                    mu[g] = (float)std::exp(eta); s += (double)M.rho_type[t * G + g] * mu[g];
                }
                if (s > 0) for (auto& x : mu) x = (float)(x / s);     // keep depth fixed
            }
        });
    } else die("--design must be replicate or planted");

    // ---- simulate in batches, streaming the CSR arrays to disk
    const size_t N = cells.size();
    // Exclusive mode: plan all blends first, in order. Each simulated cell prefers neighbours
    // that earlier cells have used least, and its arcs are laid end to end on each source
    // cell's circle, so a real molecule is reused only once a source cell is used up.
    const size_t MM = (size_t)std::max(1, M.m);
    std::vector<uint32_t> offs, pcell; std::vector<float> pw; std::vector<uint8_t> pmn;
    if (o.exclusive) {
        offs.assign(N * MM, 0); pcell.assign(N * MM, 0); pw.assign(N * MM, 0.f); pmn.assign(N, 0);
        std::vector<uint32_t> cum(n); std::vector<float> load(n, 0.f);
        for (size_t c = 0; c < n; ++c) cum[c] = (uint32_t)(mix64(o.seed * 0xD1B54A32D192ED03ULL + c) >> 32);
        const float w0 = 0.45f * (float)std::min(1.0, o.depth);       // typical anchor share, reserved up front
        for (size_t i = 0; i < N; ++i) load[cells[i].anchor] += w0;
        Blend B;
        for (size_t i = 0; i < N; ++i) {
            const size_t a = cells[i].anchor;
            Rng rng(o.seed, i ^ 0xB1E4D00000000000ULL); draw_blend(M, a, rng, B, load.data(), o.balance);
            pmn[i] = (uint8_t)B.m;
            for (size_t q = 0; q < B.m; ++q) {
                const uint32_t c = B.cell[q];
                const float p = (float)std::min(1.0, B.w[q] * (double)M.lib[a] * o.depth / (double)M.lib[c]);
                pcell[i * MM + q] = c; pw[i * MM + q] = (float)B.w[q];
                offs[i * MM + q] = cum[c]; cum[c] += (uint32_t)((double)p * 4294967295.0);
                load[c] += q == 0 ? p - w0 : p;
            }
        }
        // How far past the molecule budget is this request? load ends as each reference cell's total
        // demand; the budget is the reference cells the design draws on (control cells only, for planted).
        double asked = 0, beyond = 0; size_t used = 0;
        for (size_t c = 0; c < n; ++c) { asked += load[c]; beyond += std::max(0.f, load[c] - 1.f); used += load[c] > 0.f; }
        const double times = asked / (double)std::max<size_t>(used, 1);
        std::fprintf(stderr, "[simulate] molecules: %zu reference cells are drawn on, %.2f times over on average; %.0f%% of the request falls on cells already used up\n",
                     used, times, 100.0 * beyond / std::max(asked, 1e-9));
        if (times > 2.0)
            std::fprintf(stderr, "[simulate] warning: this asks for more than twice the molecules the reference cells hold. Simulated cells will share molecules and are not independent of each other; see README, Limits.\n");
    }
    NpyStream<uint32_t> s_idx(o.out + "/indices.npy"), s_val(o.out + "/data.npy");
    std::vector<uint64_t> indptr; indptr.reserve(N + 1); indptr.push_back(0);
    const size_t batch = 1 << 17, chunk = 256;
    double t1 = now_sec();
    for (size_t b0 = 0; b0 < N; b0 += batch) {
        const size_t b1 = std::min(N, b0 + batch), nchunk = (b1 - b0 + chunk - 1) / chunk;
        std::vector<std::vector<uint32_t>> ci(nchunk), cv(nchunk); std::vector<std::vector<uint32_t>> cl(nchunk);
        parallel_for(nchunk, o.threads, 1, [&](size_t cb, size_t ce, int) {
            Scratch sc(G);
            for (size_t c = cb; c < ce; ++c) {
                size_t lo = b0 + c * chunk, hi = std::min(b1, lo + chunk);
                ci[c].reserve((hi - lo) * 1024); cv[c].reserve((hi - lo) * 1024);
                for (size_t i = lo; i < hi; ++i) {
                    size_t before = ci[c].size();
                    const float* mu = cells[i].mult >= 0 ? mults[(size_t)cells[i].mult].data() : nullptr;
                    if (o.exclusive) sim_cell(M, o, GT, cells[i], mu, i, sc, ci[c], cv[c], &offs[i * MM], &pcell[i * MM], &pw[i * MM], pmn[i]);
                    else sim_cell(M, o, GT, cells[i], mu, i, sc, ci[c], cv[c]);
                    cl[c].push_back((uint32_t)(ci[c].size() - before));
                }
            }
        });
        for (size_t c = 0; c < nchunk; ++c) {
            s_idx.append(ci[c].data(), ci[c].size()); s_val.append(cv[c].data(), cv[c].size());
            for (uint32_t l : cl[c]) indptr.push_back(indptr.back() + l);
        }
    }
    double t_sim = now_sec() - t1;
    s_idx.close(); s_val.close();
    npy_write(o.out + "/indptr.npy", indptr);
    write_lines(o.out + "/var.tsv", M.genes, "gene");
    {
        std::ofstream ob(o.out + "/obs.tsv");
        ob << "cell\tcell_type\tsample\tcondition\tbase_sample\tanchor\n";
        for (size_t i = 0; i < N; ++i) {
            const SimCell& c = cells[i];
            ob << "sim" << i << '\t' << M.type.levels[(size_t)M.type.code[c.anchor]] << '\t' << donor_name[c.donor] << '\t'
               << donor_cond[c.donor] << '\t' << donor_base[c.donor] << '\t' << c.anchor << '\n';
        }
    }
    if (o.write_mtx) {       // optional MatrixMarket copy, genes x cells as in 10x output
        std::vector<uint32_t> idx = npy_read<uint32_t>(o.out + "/indices.npy"), val = npy_read<uint32_t>(o.out + "/data.npy");
        FILE* f = std::fopen((o.out + "/matrix.mtx").c_str(), "w");
        if (!f) die("cannot write matrix.mtx");
        std::fprintf(f, "%%%%MatrixMarket matrix coordinate integer general\n%zu %zu %zu\n", G, N, idx.size());
        for (size_t i = 0; i < N; ++i) for (uint64_t k = indptr[i]; k < indptr[i + 1]; ++k) std::fprintf(f, "%u %zu %u\n", idx[k] + 1, i + 1, val[k]);
        std::fclose(f);
    }
    std::fprintf(stderr, "[simulate] %zu cells, %llu counts entries; model load %.2fs, simulation %.2fs (%.0f cells/s on %d threads), total %.2fs\n",
                 N, (unsigned long long)indptr.back(), t_load, t_sim, (double)N / std::max(t_sim, 1e-9), o.threads, now_sec() - t0);
    return 0;
}
