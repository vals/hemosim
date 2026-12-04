// hemosim simulate: draw cells from a fitted model under a chosen design.
#pragma once
#include "model.hpp"

struct SimOpts {
    std::string model, out, design = "replicate", control, treatment, effects = "estimated", types, composition;
    size_t n_cells = 0, donors = 3, cells_per_donor = 2000, batches = 1;
    int threads = 0;
    double depth = 1.0, latent_scale = 1.0, dispersion_scale = 1.0, donor_sd = 1.0, effect_scale = 1.0, bandwidth = -1.0;
    double de_prob = 0.1, de_lfc_sd = 1.0, min_log2fc = 0.0, batch_sd = 0.25;
    bool paired = false, write_mtx = false, state_shift = true, write_latent = false, donor_structured = true;
    uint64_t seed = 1;
};

// One simulated "donor x cell type": the multiplier-adjusted baseline, the state weights and where they came from.
struct Stratum {
    uint32_t type = 0, donor = 0;
    std::vector<float> bm;            // p * multiplier, length G
    StateDist states;                 // which cell states this donor's cells are drawn from
};
struct SimCell { uint32_t stratum; };

static int run_simulate(SimOpts o) {
    if (o.threads <= 0) o.threads = (int)std::max(1u, std::thread::hardware_concurrency());
    const double t0 = now_sec();
    Model M = load_model(o.model);
    const size_t G = M.G(), T = M.types.size(), S = M.samples.size(), C = M.conds.size();
    const double h = o.bandwidth >= 0 ? o.bandwidth : M.bandwidth;
    if (h > 1.0) die("--bandwidth must be between 0 and 1");
    std::string cmd = "mkdir -p '" + o.out + "'";
    if (std::system(cmd.c_str()) != 0) die("cannot create " + o.out);
    auto cond_of = [&](const std::string& name) { for (size_t i = 0; i < C; ++i) if (M.conds[i] == name) return (int)i; return -1; };
    std::vector<char> use_type(T, 1);
    if (!o.types.empty()) {
        std::fill(use_type.begin(), use_type.end(), 0); std::stringstream ss(o.types); std::string tk;
        while (std::getline(ss, tk, ',')) { bool ok = false; for (size_t t = 0; t < T; ++t) if (M.types[t] == tk) { use_type[t] = 1; ok = true; } if (!ok) die("unknown cell type '" + tk + "'"); }
    }
    Rng rng(o.seed, 0xFEEDFACEULL);
    std::vector<Stratum> strata; std::vector<SimCell> cells;
    std::vector<std::string> donor_name, donor_cond, donor_base; std::vector<size_t> donor_batch;
    // per-gene dispersion per type, after the user's scale
    std::vector<std::vector<float>> phis(T, std::vector<float>(G, 0.f));
    for (size_t t = 0; t < T; ++t) for (size_t g = 0; g < G; ++g) phis[t][g] = (float)((double)M.T[t].phi[g] * o.dispersion_scale);
    auto make_stratum = [&](size_t t, size_t donor, const float* mult, size_t state_sample) {
        Stratum st; st.type = (uint32_t)t; st.donor = (uint32_t)donor; const TypeModel& tm = M.T[t];
        st.bm.resize(G); double nrm = 0;
        for (size_t g = 0; g < G; ++g) { st.bm[g] = tm.p[g] * mult[g]; nrm += st.bm[g]; }
        for (auto& v : st.bm) v = (float)(v / nrm);
        st.states = state_dist_sample(tm, state_sample);
        strata.push_back(std::move(st)); return strata.size() - 1;
    };
    std::vector<std::string> truth;      // rows of truth.tsv

    if (o.design == "replicate") {
        // The reference's own donors and conditions; cells in proportion to the reference.
        double ntot = 0; for (size_t t = 0; t < T; ++t) if (use_type[t]) for (size_t s = 0; s < S; ++s) ntot += M.T[t].ns[s];
        const double f = o.n_cells ? (double)o.n_cells / ntot : 1.0;
        for (size_t s = 0; s < S; ++s) { donor_name.push_back(M.samples[s]); donor_cond.push_back(M.conds[(size_t)M.sample_cond[s]]); donor_base.push_back(M.samples[s]); donor_batch.push_back(0); }
        for (size_t t = 0; t < T; ++t) if (use_type[t]) for (size_t s = 0; s < S; ++s) {
            const TypeModel& tm = M.T[t]; if (!tm.ns[s]) continue;
            const size_t k = make_stratum(t, s, &tm.donor[s * G], s);
            const size_t nc = (size_t)std::llround(f * tm.ns[s]);
            for (size_t i = 0; i < nc; ++i) cells.push_back({(uint32_t)k});
        }
    } else if (o.design == "experiment") {
        // Control and treatment arms with new donors. Every donor gets a fresh donor effect; the treatment arm
        // gets the chosen treatment effect on the mean and, optionally, the treated distribution of cell states.
        const int ctrl = cond_of(o.control.empty() ? M.control : o.control);
        if (ctrl < 0) die("control condition not found in the model");
        int trt = -1;
        const bool est = o.effects == "estimated" || o.effects == "shuffled";
        if (est) { trt = cond_of(o.treatment); if (trt < 0 || trt == ctrl) die("--treatment must name a non-control condition of the model for --effects " + o.effects); }
        else if (o.effects != "none" && o.effects != "random" && o.effects.rfind("file:", 0) != 0) die("--effects must be estimated, shuffled, random, none or file:<tsv>");
        // treatment log fold change per type and gene (natural log) and its ground truth
        std::vector<std::vector<float>> delta(T, std::vector<float>(G, 0.f));
        if (est) for (size_t t = 0; t < T; ++t) for (size_t g = 0; g < G; ++g) delta[t][g] = std::log(M.T[t].cond[(size_t)trt * G + g] / M.T[t].cond[(size_t)ctrl * G + g]);
        if (o.effects == "shuffled") {       // same effect sizes on other genes of similar expression: a known, new set of affected genes
            std::vector<double> mean(G, 0.0); for (size_t t = 0; t < T; ++t) for (size_t g = 0; g < G; ++g) mean[g] += M.T[t].p[g];
            std::vector<uint32_t> ord(G); for (uint32_t g = 0; g < G; ++g) ord[g] = g;
            std::sort(ord.begin(), ord.end(), [&](uint32_t a, uint32_t b) { return mean[a] < mean[b]; });
            const size_t nb = 50; std::vector<std::vector<float>> d2(T, std::vector<float>(G, 0.f));
            for (size_t b = 0; b < nb; ++b) {
                const size_t lo = b * G / nb, hi = (b + 1) * G / nb; std::vector<uint32_t> src(ord.begin() + (long)lo, ord.begin() + (long)hi), dst = src;
                for (size_t k = dst.size(); k > 1; --k) std::swap(dst[k - 1], dst[rng.below((uint32_t)k)]);
                for (size_t i = 0; i < src.size(); ++i) for (size_t t = 0; t < T; ++t) d2[t][dst[i]] = delta[t][src[i]];
            }
            delta.swap(d2);
        } else if (o.effects == "random") {  // a share de_prob of genes per cell type, log2 fold change ~ N(0, de_lfc_sd^2)
            for (size_t t = 0; t < T; ++t) for (size_t g = 0; g < G; ++g) if (rng.uniform() < o.de_prob) delta[t][g] = (float)(rng.normal() * o.de_lfc_sd * 0.6931471805599453);
        } else if (o.effects.rfind("file:", 0) == 0) {
            Table tb = read_tsv(o.effects.substr(5)); std::map<std::string, uint32_t> gi; for (uint32_t g = 0; g < G; ++g) gi[M.genes[g]] = g;
            const auto& ct = tb.col("cell_type"); const auto& gn = tb.col("gene"); const auto& lf = tb.col("log2fc");
            for (size_t i = 0; i < tb.rows(); ++i) { auto it = gi.find(gn[i]); if (it == gi.end()) continue;
                for (size_t t = 0; t < T; ++t) if (ct[i] == M.types[t] || ct[i] == "*") delta[t][it->second] = (float)(std::stod(lf[i]) * 0.6931471805599453); }
        }
        for (size_t t = 0; t < T; ++t) for (auto& dl : delta[t]) { dl = (float)(dl * o.effect_scale); if (std::fabs(dl) < o.min_log2fc * 0.6931471805599453) dl = 0.f; }
        const bool shift = o.state_shift && o.effects == "estimated";      // treated cells also take the treated state distribution
        std::vector<size_t> base_c, base_t;
        for (size_t s = 0; s < S; ++s) { if (M.sample_cond[s] == ctrl) base_c.push_back(s); if (shift && M.sample_cond[s] == trt) base_t.push_back(s); }
        if (base_c.empty()) die("no control samples in the model");
        if (!shift) base_t = base_c;
        for (size_t k = base_c.size(); k > 1; --k) std::swap(base_c[k - 1], base_c[rng.below((uint32_t)k)]);
        for (size_t k = base_t.size(); k > 1; --k) std::swap(base_t[k - 1], base_t[rng.below((uint32_t)k)]);
        std::vector<float> mult(G);
        std::vector<double> comp_frac;
        if (!o.composition.empty()) {
            comp_frac.assign(T, 0.0); Table tb = read_tsv(o.composition); const auto& ct = tb.col("cell_type"); const auto& fr = tb.col("fraction");
            for (size_t i = 0; i < tb.rows(); ++i) { bool ok = false; for (size_t t = 0; t < T; ++t) if (M.types[t] == ct[i]) { comp_frac[t] = std::stod(fr[i]); ok = true; } if (!ok) die("unknown cell type '" + ct[i] + "' in " + o.composition); }
        }
        // batch effects: one multiplicative factor per gene and batch, shared by all cell types; donor v of each arm is in batch v mod B
        const size_t NB = std::max<size_t>(1, o.batches); std::vector<std::vector<float>> bfac(NB, std::vector<float>(G, 0.f));
        if (NB > 1) {
            Rng br(o.seed, 0xBA7C4ULL); const double sd = o.batch_sd * 0.6931471805599453;
            for (size_t b = 0; b < NB; ++b) for (size_t g = 0; g < G; ++g) bfac[b][g] = (float)(sd * br.normal());
            std::vector<std::string> rows; rows.reserve(G);
            for (size_t g = 0; g < G; ++g) { std::string r = M.genes[g]; char buf[32]; for (size_t b = 0; b < NB; ++b) { std::snprintf(buf, sizeof buf, "\t%.5f", bfac[b][g] / 0.6931471805599453); r += buf; } rows.push_back(r); }
            std::string hd = "gene"; for (size_t b = 0; b < NB; ++b) hd += "\tlog2_factor_batch" + std::to_string(b + 1);
            write_lines(o.out + "/batches.tsv", rows, hd);
        }
        // New donors. A real donor's deviation from its condition is a pattern over genes (and cell types), not independent
        // noise per gene. A new donor's effect is therefore a random combination of the reference donors' deviations, with the
        // same weights in every cell type, rescaled per gene to the fitted between-donor variance tau2.
        size_t n_dev = 0; { std::vector<int> per(C, 0); for (size_t s = 0; s < S; ++s) per[(size_t)M.sample_cond[s]]++; for (size_t c = 0; c < C; ++c) if (per[c] > 1) n_dev += (size_t)per[c] - 1; }
        const bool structured = o.donor_structured && n_dev >= 1;
        std::vector<std::vector<float>> dev(T), dsc(T);
        if (structured) for (size_t t = 0; t < T; ++t) if (use_type[t]) {
            const TypeModel& tm = M.T[t]; dev[t].assign(S * G, 0.f); dsc[t].assign(G, 0.f);
            for (size_t s = 0; s < S; ++s) if (tm.ns[s]) for (size_t g = 0; g < G; ++g) dev[t][s * G + g] = std::log(tm.donor[s * G + g] / tm.cond[(size_t)M.sample_cond[s] * G + g]);
            for (size_t g = 0; g < G; ++g) {
                double v = 0; for (size_t s = 0; s < S; ++s) v += (double)dev[t][s * G + g] * dev[t][s * G + g];
                v /= (double)n_dev; dsc[t][g] = v > 0 ? (float)std::min(3.0, std::sqrt((double)tm.tau2[g] / v)) : 0.f;
            }
        }
        for (int arm = 0; arm < 2; ++arm) for (size_t v = 0; v < o.donors; ++v) {
            const std::vector<size_t>& pool = arm ? base_t : base_c;
            const size_t bs = pool[(o.paired && !shift ? v : v + (size_t)arm * (shift ? 0 : o.donors)) % pool.size()];
            const size_t did = donor_name.size();
            donor_name.push_back(std::string(arm ? "trt" : "ctrl") + "_d" + std::to_string(v + 1)); donor_cond.push_back(arm ? "treatment" : "control"); donor_base.push_back(M.samples[bs]); donor_batch.push_back(v % NB);
            const float* bf = bfac[v % NB].data();
            std::vector<double> wd(S, 0.0); { Rng wr(o.seed, 0xD0E00000ULL + (o.paired ? v : did)); for (auto& x : wd) x = wr.normal() / std::sqrt((double)std::max<size_t>(1, n_dev)); }
            std::vector<double> eg(G);
            // cell type composition: the base sample's, or the requested one for the types that sample has
            std::vector<double> frac(T, 0.0); double nt = 0;
            for (size_t t = 0; t < T; ++t) if (use_type[t] && M.T[t].ns[bs]) { frac[t] = comp_frac.empty() ? (double)M.T[t].ns[bs] : comp_frac[t]; nt += frac[t]; }
            if (nt == 0) die("base sample " + M.samples[bs] + " has no cells of the requested types");
            size_t given = 0, last = 0;
            for (size_t t = 0; t < T; ++t) if (frac[t] > 0) {
                const TypeModel& tm = M.T[t];
                Rng dr(o.seed, 0xD0000000ULL + (o.paired ? v : did) * 65536ULL + t);       // paired: the same donor effect in both arms
                if (structured) {
                    std::fill(eg.begin(), eg.end(), 0.0);
                    for (size_t s = 0; s < S; ++s) if (tm.ns[s]) { const double w = wd[s]; const float* dv = &dev[t][s * G]; for (size_t g = 0; g < G; ++g) eg[g] += w * dv[g]; }
                    for (size_t g = 0; g < G; ++g) eg[g] *= (double)dsc[t][g] * o.donor_sd;
                } else for (size_t g = 0; g < G; ++g) eg[g] = std::sqrt((double)tm.tau2[g]) * o.donor_sd * dr.normal();
                for (size_t g = 0; g < G; ++g)         // control effect x treatment effect x the new donor's effect x batch
                    mult[g] = (float)((double)tm.cond[(size_t)ctrl * G + g] * std::exp((arm ? (double)delta[t][g] : 0.0) + eg[g] + (double)bf[g]));
                last = make_stratum(t, did, mult.data(), bs);
                const size_t nc = std::min((size_t)std::llround((double)o.cells_per_donor * frac[t] / nt), o.cells_per_donor - given); given += nc;
                for (size_t i = 0; i < nc; ++i) cells.push_back({(uint32_t)last});
            }
            for (; given < o.cells_per_donor; ++given) cells.push_back({(uint32_t)last});
        }
        // ground truth: planted log2 fold change, and the fold change of the population means including any state shift
        truth.reserve(T * G);
        for (size_t t = 0; t < T; ++t) if (use_type[t]) {
            const TypeModel& tm = M.T[t];
            std::vector<double> ea(G, 0.0), eb(G, 0.0);
            if (shift) {         // Monte Carlo over cell states of each arm, no donor effect, unit depth scale
                std::vector<float> bc(G), bt(G), r(G), mu(G), z(std::max<size_t>((size_t)tm.d, 1)); double nc_ = 0, nt_ = 0;
                for (size_t g = 0; g < G; ++g) { bc[g] = tm.p[g] * tm.cond[(size_t)ctrl * G + g]; bt[g] = bc[g] * std::exp(delta[t][g]); nc_ += bc[g]; nt_ += bt[g]; }
                for (size_t g = 0; g < G; ++g) { bc[g] = (float)(bc[g] / nc_); bt[g] = (float)(bt[g] / nt_); }
                Rng mr(o.seed, 0x7127000ULL + t);
                const StateDist dc = state_dist_cond(tm, M.sample_cond, (size_t)ctrl), dt = state_dist_cond(tm, M.sample_cond, (size_t)trt);
                if (!dc.empty() && !dt.empty()) for (int i = 0; i < 2000; ++i) {
                    double L; draw_state(tm, dc.pick(mr), mr, o.latent_scale, h, z.data(), L); cell_means(tm, bc.data(), z.data(), L, M.theta, M.floor, r.data(), mu.data());
                    for (size_t g = 0; g < G; ++g) ea[g] += mu[g] / L;
                    draw_state(tm, dt.pick(mr), mr, o.latent_scale, h, z.data(), L); cell_means(tm, bt.data(), z.data(), L, M.theta, M.floor, r.data(), mu.data());
                    for (size_t g = 0; g < G; ++g) eb[g] += mu[g] / L;
                }
            }
            double sc = 0, stt = 0; for (size_t g = 0; g < G; ++g) { const double b = tm.p[g] * tm.cond[(size_t)ctrl * G + g]; sc += b; stt += b * std::exp((double)delta[t][g]); }
            for (size_t g = 0; g < G; ++g) {
                const double planted = delta[t][g] / 0.6931471805599453, rel = planted - std::log2(stt / sc);
                const double total = shift && ea[g] > 0 && eb[g] > 0 ? std::log2(eb[g] / ea[g]) : rel;
                char buf[256]; std::snprintf(buf, sizeof buf, "%s\t%s\t%.6g\t%.5f\t%.5f\t%.5f\t%.5g", tm.name.c_str(), M.genes[g].c_str(), tm.p[g] * tm.cond[(size_t)ctrl * G + g] / sc, planted, rel, total, (double)tm.phi[g] * o.dispersion_scale);
                truth.push_back(buf);
            }
        }
    } else die("--design must be replicate or experiment");

    // ---- draw the cells, streaming the CSR arrays to disk
    const size_t N = cells.size();
    NpyStream<uint32_t> s_idx(o.out + "/indices.npy"), s_val(o.out + "/data.npy");
    std::vector<uint64_t> indptr; indptr.reserve(N + 1); indptr.push_back(0);
    std::vector<float> libs(N); std::vector<uint32_t> comp(N);
    size_t Dmax = 1; for (auto& tm : M.T) Dmax = std::max(Dmax, (size_t)tm.d);
    std::vector<float> lat; if (o.write_latent) lat.assign(N * Dmax, 0.f);
    const size_t batch = 1 << 16, chunk = 128;

    const double t1 = now_sec();
    for (size_t b0 = 0; b0 < N; b0 += batch) {
        const size_t b1 = std::min(N, b0 + batch), nchunk = (b1 - b0 + chunk - 1) / chunk;
        std::vector<std::vector<uint32_t>> ci(nchunk), cv(nchunk), cl(nchunk);
        parallel_for(nchunk, o.threads, 1, [&](size_t cb, size_t ce, int) {
            std::vector<float> r(G), mu(G), z(Dmax); std::vector<uint16_t> rb(G + 8); std::vector<uint8_t> fl(G + 8, 0); std::vector<uint32_t> cand(G + 8);
            for (size_t c = cb; c < ce; ++c) {
                const size_t lo = b0 + c * chunk, hi = std::min(b1, lo + chunk);
                ci[c].reserve((hi - lo) * 1500); cv[c].reserve((hi - lo) * 1500);
                for (size_t i = lo; i < hi; ++i) {
                    Rng cr(o.seed, i);
                    const Stratum& st = strata[cells[i].stratum]; const TypeModel& tm = M.T[st.type]; const size_t d = (size_t)tm.d;
                    const size_t k = st.states.pick(cr); double L;
                    draw_state(tm, k, cr, o.latent_scale, h, z.data(), L); L *= o.depth;
                    libs[i] = (float)L; comp[i] = (uint32_t)k;
                    if (o.write_latent) for (size_t j = 0; j < d; ++j) lat[i * Dmax + j] = z[j];
                    cell_means(tm, st.bm.data(), z.data(), L, M.theta, M.floor, r.data(), mu.data());
                    const float* ph = phis[st.type].data(); const size_t before = ci[c].size();
                    // Screen: 16 random bits b per gene. With v uniform in [b, b + 1) / 2^16, v >= mean is a certain zero
                    // (P(0) >= 1 - mean for any mean-one multiplier), so only genes with b / 2^16 < mean go on to the exact draw.
                    for (size_t g = 0; g < G; g += 4) { const uint64_t w = cr.next(); rb[g] = (uint16_t)w; rb[g + 1] = (uint16_t)(w >> 16); rb[g + 2] = (uint16_t)(w >> 32); rb[g + 3] = (uint16_t)(w >> 48); }
                    for (size_t g = 0; g < G; ++g) { const float t = mu[g] * 65536.f; const uint32_t th = t >= 65535.f ? 65536u : (uint32_t)t + 1u; fl[g] = (uint8_t)((uint32_t)rb[g] < th); }
                    size_t nc = 0;
                    for (size_t g = 0; g < G; g += 8) {
                        uint64_t w; std::memcpy(&w, &fl[g], 8);
                        while (w) { const unsigned bpos = (unsigned)__builtin_ctzll(w) >> 3; if (g + bpos < G) cand[nc++] = (uint32_t)(g + bpos); w &= ~(0xFFull << (8 * bpos)); }
                    }
                    for (size_t j = 0; j < nc; ++j) {
                        const uint32_t q = cand[j]; const double lam = mu[q]; uint32_t y;
                        if (lam < 10.0) {
                            const double v = ((double)rb[q] + cr.uniform()) * 0x1.0p-16;
                            if (v >= lam) continue;
                            // P(count >= 2) <= lam^2 (1 + phi) / 2 =: b2 and P(count >= 1) >= lam - b2, so v between them is exactly one count
                            const double b2 = 0.5 * lam * lam * (1.0 + (double)ph[q]);
                            y = (v > b2 && v < lam - b2) ? 1u : count_from_uniform(lam, ph[q], v);
                        } else y = draw_count(lam, ph[q], cr);
                        if (y) { ci[c].push_back(q); cv[c].push_back(y); }
                    }
                    cl[c].push_back((uint32_t)(ci[c].size() - before));
                }
            }
        });
        for (size_t c = 0; c < nchunk; ++c) {
            s_idx.append(ci[c].data(), ci[c].size()); s_val.append(cv[c].data(), cv[c].size());
            for (uint32_t l : cl[c]) indptr.push_back(indptr.back() + l);
        }
    }
    const double t_sim = now_sec() - t1;
    s_idx.close(); s_val.close();
    npy_write(o.out + "/indptr.npy", indptr);
    write_lines(o.out + "/var.tsv", M.genes, "gene");
    {
        std::ofstream ob(o.out + "/obs.tsv");
        ob << "cell\tcell_type\tsample\tcondition\tbatch\tbase_sample\tlibrary_size\tstate_component\n";
        for (size_t i = 0; i < N; ++i) {
            const Stratum& st = strata[cells[i].stratum];
            ob << "sim" << i << '\t' << M.types[st.type] << '\t' << donor_name[st.donor] << '\t' << donor_cond[st.donor] << '\t' << "batch" << donor_batch[st.donor] + 1 << '\t' << donor_base[st.donor] << '\t' << libs[i] << '\t' << comp[i] << '\n';
        }
    }
    if (!truth.empty()) write_lines(o.out + "/truth.tsv", truth, "cell_type\tgene\tcontrol_expression\tlog2fc_planted\tlog2fc_relative\tlog2fc_total\tdispersion");
    if (o.write_latent) npy_write(o.out + "/latent.npy", lat.data(), {N, Dmax});
    if (o.write_mtx) {
        std::vector<uint32_t> idx = npy_read<uint32_t>(o.out + "/indices.npy"), val = npy_read<uint32_t>(o.out + "/data.npy");
        FILE* f = std::fopen((o.out + "/matrix.mtx").c_str(), "w");
        if (!f) die("cannot write matrix.mtx");
        std::fprintf(f, "%%%%MatrixMarket matrix coordinate integer general\n%zu %zu %zu\n", G, N, idx.size());
        for (size_t i = 0; i < N; ++i) for (uint64_t k = indptr[i]; k < indptr[i + 1]; ++k) std::fprintf(f, "%u %zu %u\n", idx[k] + 1, i + 1, val[k]);
        std::fclose(f);
    }
    std::fprintf(stderr, "[simulate] %zu cells x %zu genes, %llu non-zero counts; drawing %.2fs (%.0f cells/s on %d threads), total %.2fs\n",
                 N, G, (unsigned long long)indptr.back(), t_sim, (double)N / std::max(t_sim, 1e-9), o.threads, now_sec() - t0);
    return 0;
}
