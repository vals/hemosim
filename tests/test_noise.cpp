// Unit test of the count noise: the gamma-Poisson sampler, with and without the zero screen, against theory.
#include "../src/model.hpp"
int main() {
    Rng rng(1, 2); int bad = 0; const size_t N = 4000000;
    std::printf("    lam      phi |   mean/lam  var/theory  P(0) sim   theory | screened: mean/lam  P(0)\n");
    for (double lam : {0.001, 0.05, 0.7, 4.0, 9.5, 25.0, 300.0}) for (double phi : {0.0, 0.05, 1.0, 8.0, 70.0}) {
        double s1 = 0, s2 = 0, z = 0, t1 = 0, tz = 0;
        for (size_t i = 0; i < N; ++i) {
            const double y = draw_count(lam, phi, rng); s1 += y; s2 += y * y; z += y == 0;
            double ys = 0;                                   // the simulator's path: 32-bit screen, then the exact draw
            if (lam < 10.0) { const uint32_t b = (uint32_t)rng.next(); const float m = (float)lam; const uint32_t th = m >= 1.f ? 0xFFFFFFFFu : (uint32_t)(m * 4294967296.f) + 1u;
                if ((b < th) | (m >= 1.f)) { const double v = ((double)b + rng.uniform()) * 0x1.0p-32; if (v < lam) ys = count_from_uniform(lam, phi, v); } }
            else ys = draw_count(lam, phi, rng);
            t1 += ys; tz += ys == 0;
        }
        const double m = s1 / N, v = s2 / N - m * m, vt = lam + phi * lam * lam, z0 = z / N, zt = phi > 1e-3 ? std::pow(1 + phi * lam, -1 / phi) : std::exp(-lam);
        const double se = std::sqrt(vt / N), tol_v = phi > 5 ? 0.35 : 0.06;       // heavy tails: the sample variance itself is noisy
        const bool ok = std::fabs(m - lam) < 5 * se + 1e-9 && std::fabs(t1 / N - lam) < 5 * se + 1e-9 && std::fabs(z0 - zt) < 0.002 && std::fabs(tz / N - zt) < 0.002 && std::fabs(v / vt - 1) < tol_v;
        std::printf("%7.3f %8.2f | %10.4f %11.4f %9.5f %8.5f | %18.4f %9.5f %s\n", lam, phi, m / lam, v / vt, z0, zt, t1 / N / lam, tz / N, ok ? "" : "  <-- off"); bad += !ok;
    }
    std::printf(bad ? "FAIL %d settings off\n" : "PASS count sampler matches theory in all settings\n", bad);
    return bad;
}
