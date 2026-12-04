// Where does the time per simulated cell go?  usage: profile_cell <model_dir>
#include "../src/model.hpp"
int main(int, char** argv) {
    Model M = load_model(argv[1]); const size_t G = M.G();
    size_t t = 0; for (size_t k = 0; k < M.T.size(); ++k) if (M.T[k].n > M.T[t].n) t = k;
    const TypeModel& tm = M.T[t]; std::printf("type %s: n=%u d=%d G=%zu\n", tm.name.c_str(), tm.n, tm.d, G);
    std::vector<float> bm(G), r(G), mu(G), z(64); double nrm = 0; for (size_t g = 0; g < G; ++g) { bm[g] = tm.p[g] * tm.donor[g]; nrm += bm[g]; } for (auto& v : bm) v = (float)(v / nrm);
    const float* ph = tm.phi.data();
    std::vector<uint16_t> rb(G + 8); std::vector<uint8_t> fl(G + 8, 0); std::vector<uint32_t> cand(G + 8), ci, cv;
    StateDist sd = state_dist_sample(tm, 0); Rng cr(1, 1); const int N = 5000; double L = 0, ta = 0, tb = 0, tc = 0, t5 = 0, t6 = 0, t7 = 0, t8 = 0; size_t nnz = 0, nexact = 0, ncand = 0;
    for (int i = 0; i < N; ++i) {
        double t0 = now_sec(); draw_state(tm, sd.pick(cr), cr, 1.0, 0.3, z.data(), L); double t1 = now_sec();
        std::copy(tm.c.begin(), tm.c.end(), r.begin());
        cblas_sgemv(CblasRowMajor, CblasTrans, tm.d, (int)G, 1.0f, tm.V.data(), (int)G, z.data(), 1, 1.0f, r.data(), 1); double t2 = now_sec();
        cell_means(tm, bm.data(), z.data(), L, M.theta, M.floor, r.data(), mu.data()); double t3 = now_sec();
        for (size_t g = 0; g < G; g += 4) { const uint64_t w = cr.next(); rb[g] = (uint16_t)w; rb[g + 1] = (uint16_t)(w >> 16); rb[g + 2] = (uint16_t)(w >> 32); rb[g + 3] = (uint16_t)(w >> 48); }
        double t4 = now_sec();
        for (size_t g = 0; g < G; ++g) { const float tt = mu[g] * 65536.f; const uint32_t th = tt >= 65535.f ? 65536u : (uint32_t)tt + 1u; fl[g] = (uint8_t)((uint32_t)rb[g] < th); }
        double t5a = now_sec();
        size_t nc = 0;
        for (size_t g = 0; g < G; g += 8) { uint64_t w; std::memcpy(&w, &fl[g], 8); while (w) { const unsigned bpos = (unsigned)__builtin_ctzll(w) >> 3; if (g + bpos < G) cand[nc++] = (uint32_t)(g + bpos); w &= ~(0xFFull << (8 * bpos)); } }
        double t6a = now_sec(); ncand += nc; ci.clear(); cv.clear();
        for (size_t j = 0; j < nc; ++j) {
            const uint32_t q = cand[j]; const double lam = mu[q]; uint32_t y;
            if (lam < 10.0) {
                const double v = ((double)rb[q] + cr.uniform()) * 0x1.0p-16; if (v >= lam) continue;
                const double b2 = 0.5 * lam * lam * (1.0 + (double)ph[q]);
                if (v > b2 && v < lam - b2) y = 1u; else { y = count_from_uniform(lam, ph[q], v); ++nexact; }
            } else y = draw_count(lam, ph[q], cr);
            if (y) { ci.push_back(q); cv.push_back(y); }
        }
        double t7a = now_sec(); nnz += ci.size();
        ta += t1 - t0; tb += t2 - t1; tc += t3 - t2; t5 += t4 - t3; t6 += t5a - t4; t7 += t6a - t5a; t8 += t7a - t6a;
    }
    const double u = 1e6 / N;
    std::printf("per cell (microseconds): state %.1f | gemv %.1f | cell_means (gemv + means loop) %.1f | random bits %.1f | screen %.1f | collect %.1f | exact draws %.1f | sum %.1f\n", ta * u, tb * u, tc * u, t5 * u, t6 * u, t7 * u, t8 * u, (ta + tc + t5 + t6 + t7 + t8) * u);
    std::printf("per cell: candidates %.0f, of which full inversion %.0f, non-zero counts %.0f\n", (double)ncand / N, (double)nexact / N, (double)nnz / N);
}
