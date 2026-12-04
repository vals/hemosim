// Small dense linear algebra: Gram-Schmidt and a Jacobi eigen-solver (enough for a randomized SVD).
#pragma once
#include "util.hpp"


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
