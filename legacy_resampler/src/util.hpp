// hemosim utilities: RNG, threading, .npy and .tsv I/O. No third-party dependencies.
#pragma once
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

[[noreturn]] inline void die(const std::string& msg) {
    std::fprintf(stderr, "hemosim: error: %s\n", msg.c_str());
    std::exit(1);
}

// ----------------------------------------------------------------------------- RNG
inline uint64_t splitmix64(uint64_t& x) {
    uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

// xoshiro256++. Every simulated cell gets its own stream seeded from (seed, cell index),
// so output is identical for any thread count.
struct Rng {
    uint64_t s[4];
    explicit Rng(uint64_t seed, uint64_t stream = 0) {
        uint64_t x = seed ^ (0xD1B54A32D192ED03ULL * (stream + 1));
        for (auto& v : s) v = splitmix64(x);
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next() {
        const uint64_t r = rotl(s[0] + s[3], 23) + s[0];
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
        return r;
    }
    inline double uniform() { return (next() >> 11) * 0x1.0p-53; }                 // [0, 1)
    inline double uniform_pos() { return ((next() >> 11) + 1) * 0x1.0p-53; }        // (0, 1]
    inline uint32_t below(uint32_t n) { return (uint32_t)(((next() >> 32) * (uint64_t)n) >> 32); }
    inline double exponential() { return -std::log(uniform_pos()); }
    inline double normal() {
        double u = uniform_pos(), v = uniform();
        return std::sqrt(-2.0 * std::log(u)) * std::cos(6.283185307179586 * v);
    }
    // Marsaglia-Tsang gamma, shape a > 0, scale 1.
    double gamma(double a) {
        if (a < 1.0) return gamma(a + 1.0) * std::pow(uniform_pos(), 1.0 / a);
        const double d = a - 1.0 / 3.0, c = 1.0 / std::sqrt(9.0 * d);
        for (;;) {
            double x = normal(), v = 1.0 + c * x;
            if (v <= 0) continue;
            v = v * v * v;
            double u = uniform_pos();
            if (std::log(u) < 0.5 * x * x + d - d * v + d * std::log(v)) return d * v;
        }
    }
    uint32_t poisson(double lam) {
        if (lam <= 0) return 0;
        if (lam < 30.0) {                         // Knuth multiplication
            const double L = std::exp(-lam);
            uint32_t k = 0; double p = uniform();
            while (p > L) { ++k; p *= uniform(); }
            return k;
        }
        std::poisson_distribution<uint32_t> d(lam);
        return d(*this);
    }
    uint32_t binomial(uint32_t n, double p) {
        if (p <= 0 || n == 0) return 0;
        if (p >= 1) return n;
        if (n <= 12) {
            const uint64_t thr = (uint64_t)(p * 4294967296.0);
            uint32_t k = 0;
            for (uint32_t i = 0; i < n; ++i) k += ((next() >> 32) < thr);
            return k;
        }
        std::binomial_distribution<uint32_t> d(n, p);
        return d(*this);
    }
    // UniformRandomBitGenerator interface for <random> distributions.
    using result_type = uint64_t;
    static constexpr uint64_t min() { return 0; }
    static constexpr uint64_t max() { return ~0ULL; }
    uint64_t operator()() { return next(); }
};

// ----------------------------------------------------------------------------- threads
// f(begin, end, thread_id) over [0, n) in dynamically scheduled chunks.
template <class F>
void parallel_for(size_t n, int threads, size_t chunk, F f) {
    if (n == 0) return;
    threads = std::max(1, std::min<int>(threads, (int)((n + chunk - 1) / chunk)));
    if (threads == 1) { f((size_t)0, n, 0); return; }
    std::atomic<size_t> next{0};
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t)
        pool.emplace_back([&, t] {
            for (;;) {
                size_t b = next.fetch_add(chunk);
                if (b >= n) break;
                f(b, std::min(n, b + chunk), t);
            }
        });
    for (auto& th : pool) th.join();
}

// ----------------------------------------------------------------------------- .npy
struct NpyHeader { std::string descr; std::vector<size_t> shape; size_t offset = 0; };

inline NpyHeader npy_header(std::ifstream& in, const std::string& path) {
    char magic[8];
    in.read(magic, 8);
    if (!in || std::memcmp(magic, "\x93NUMPY", 6) != 0) die("not a .npy file: " + path);
    uint32_t hlen = 0;
    if (magic[6] == 1) { uint16_t h; in.read((char*)&h, 2); hlen = h; }
    else { in.read((char*)&hlen, 4); }
    std::string h(hlen, ' ');
    in.read(&h[0], hlen);
    NpyHeader out;
    size_t p = h.find("'descr'");
    size_t q1 = h.find('\'', h.find(':', p)), q2 = h.find('\'', q1 + 1);
    out.descr = h.substr(q1 + 1, q2 - q1 - 1);
    if (h.find("'fortran_order': True") != std::string::npos) die("fortran-ordered .npy not supported: " + path);
    size_t s1 = h.find('(', h.find("'shape'")), s2 = h.find(')', s1);
    std::stringstream ss(h.substr(s1 + 1, s2 - s1 - 1));
    std::string tok;
    while (std::getline(ss, tok, ',')) {
        tok.erase(std::remove(tok.begin(), tok.end(), ' '), tok.end());
        if (!tok.empty()) out.shape.push_back(std::stoull(tok));
    }
    out.offset = (size_t)in.tellg();
    return out;
}

template <class S, class T>
static void convert_block(std::ifstream& in, size_t n, std::vector<T>& out) {
    std::vector<S> buf(n);
    in.read((char*)buf.data(), (std::streamsize)(n * sizeof(S)));
    if (!in) die("truncated .npy file");
    out.resize(n);
    for (size_t i = 0; i < n; ++i) out[i] = (T)buf[i];
}

// Read any numeric .npy into a vector<T>, converting from the stored dtype.
template <class T>
std::vector<T> npy_read(const std::string& path, std::vector<size_t>* shape = nullptr) {
    std::ifstream in(path, std::ios::binary);
    if (!in) die("cannot open " + path);
    NpyHeader h = npy_header(in, path);
    size_t n = 1;
    for (size_t d : h.shape) n *= d;
    if (shape) *shape = h.shape;
    std::string d = h.descr;
    if (d[0] == '>') die("big-endian .npy not supported: " + path);
    if (d[0] == '<' || d[0] == '|' || d[0] == '=') d = d.substr(1);
    std::vector<T> out;
    if (d == "i4") convert_block<int32_t, T>(in, n, out);
    else if (d == "i8") convert_block<int64_t, T>(in, n, out);
    else if (d == "u4") convert_block<uint32_t, T>(in, n, out);
    else if (d == "u8") convert_block<uint64_t, T>(in, n, out);
    else if (d == "u2") convert_block<uint16_t, T>(in, n, out);
    else if (d == "i2") convert_block<int16_t, T>(in, n, out);
    else if (d == "u1") convert_block<uint8_t, T>(in, n, out);
    else if (d == "f4") convert_block<float, T>(in, n, out);
    else if (d == "f8") convert_block<double, T>(in, n, out);
    else die("unsupported .npy dtype '" + h.descr + "' in " + path);
    return out;
}

template <class T> inline const char* npy_descr();
template <> inline const char* npy_descr<int32_t>() { return "<i4"; }
template <> inline const char* npy_descr<uint32_t>() { return "<u4"; }
template <> inline const char* npy_descr<int64_t>() { return "<i8"; }
template <> inline const char* npy_descr<uint64_t>() { return "<u8"; }
template <> inline const char* npy_descr<float>() { return "<f4"; }
template <> inline const char* npy_descr<double>() { return "<f8"; }

inline std::string npy_make_header(const char* descr, const std::vector<size_t>& shape, size_t total = 128) {
    std::string dict = std::string("{'descr': '") + descr + "', 'fortran_order': False, 'shape': (";
    for (size_t i = 0; i < shape.size(); ++i) dict += std::to_string(shape[i]) + (shape.size() == 1 || i + 1 < shape.size() ? "," : "");
    dict += "), }";
    std::string h("\x93NUMPY\x01\x00", 8);
    uint16_t hlen = (uint16_t)(total - 10);
    h.append((char*)&hlen, 2);
    dict.resize(total - 10 - 1, ' ');
    return h + dict + "\n";
}

template <class T>
void npy_write(const std::string& path, const T* data, const std::vector<size_t>& shape) {
    size_t n = 1;
    for (size_t d : shape) n *= d;
    std::ofstream out(path, std::ios::binary);
    if (!out) die("cannot write " + path);
    std::string h = npy_make_header(npy_descr<T>(), shape);
    out.write(h.data(), (std::streamsize)h.size());
    out.write((const char*)data, (std::streamsize)(n * sizeof(T)));
}
template <class T>
void npy_write(const std::string& path, const std::vector<T>& v) { npy_write(path, v.data(), {v.size()}); }

// Append-only 1-D .npy whose length is only known at the end.
template <class T>
struct NpyStream {
    std::ofstream out; size_t n = 0; std::string path;
    explicit NpyStream(const std::string& p) : out(p, std::ios::binary), path(p) {
        if (!out) die("cannot write " + p);
        std::string h = npy_make_header(npy_descr<T>(), {0});
        out.write(h.data(), (std::streamsize)h.size());
    }
    void append(const T* d, size_t k) { out.write((const char*)d, (std::streamsize)(k * sizeof(T))); n += k; }
    void close() {
        std::string h = npy_make_header(npy_descr<T>(), {n});
        out.seekp(0); out.write(h.data(), (std::streamsize)h.size()); out.close();
    }
};

// ----------------------------------------------------------------------------- .tsv
struct Table {
    std::vector<std::string> cols;
    std::vector<std::vector<std::string>> data;   // column-major
    size_t rows() const { return data.empty() ? 0 : data[0].size(); }
    int find(const std::string& name) const {
        for (size_t i = 0; i < cols.size(); ++i) if (cols[i] == name) return (int)i;
        return -1;
    }
    const std::vector<std::string>& col(const std::string& name) const {
        int i = find(name);
        if (i < 0) die("column '" + name + "' not found");
        return data[(size_t)i];
    }
};

inline Table read_tsv(const std::string& path) {
    std::ifstream in(path);
    if (!in) die("cannot open " + path);
    Table t; std::string line;
    auto split = [](const std::string& s) {
        std::vector<std::string> out; size_t a = 0;
        for (;;) { size_t b = s.find('\t', a); out.push_back(s.substr(a, b - a)); if (b == std::string::npos) break; a = b + 1; }
        return out;
    };
    if (!std::getline(in, line)) die("empty file " + path);
    if (!line.empty() && line.back() == '\r') line.pop_back();
    t.cols = split(line); t.data.resize(t.cols.size());
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        if (line.back() == '\r') line.pop_back();
        auto f = split(line);
        if (f.size() != t.cols.size()) die("ragged row in " + path);
        for (size_t i = 0; i < f.size(); ++i) t.data[i].push_back(std::move(f[i]));
    }
    return t;
}

// Factorize strings into codes with levels in order of first appearance.
struct Factor {
    std::vector<std::string> levels; std::vector<int32_t> code;
    Factor() = default;
    explicit Factor(const std::vector<std::string>& v) {
        std::map<std::string, int32_t> m;
        code.reserve(v.size());
        for (auto& s : v) {
            auto it = m.find(s);
            if (it == m.end()) { it = m.emplace(s, (int32_t)levels.size()).first; levels.push_back(s); }
            code.push_back(it->second);
        }
    }
    int level(const std::string& s) const {
        for (size_t i = 0; i < levels.size(); ++i) if (levels[i] == s) return (int)i;
        return -1;
    }
};

inline void write_lines(const std::string& path, const std::vector<std::string>& lines, const std::string& header = "") {
    std::ofstream out(path);
    if (!out) die("cannot write " + path);
    if (!header.empty()) out << header << '\n';
    for (auto& l : lines) out << l << '\n';
}
inline std::vector<std::string> read_lines(const std::string& path, bool skip_header) {
    std::ifstream in(path);
    if (!in) die("cannot open " + path);
    std::vector<std::string> out; std::string line; bool first = true;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (first && skip_header) { first = false; continue; }
        first = false;
        out.push_back(line);
    }
    return out;
}

// ----------------------------------------------------------------------------- sparse counts
struct Csr {
    size_t n = 0, g = 0;
    std::vector<uint64_t> indptr; std::vector<uint32_t> idx; std::vector<uint32_t> val;
    size_t nnz() const { return idx.size(); }
};

inline Csr read_csr_dir(const std::string& dir, size_t n_genes) {
    Csr m;
    m.indptr = npy_read<uint64_t>(dir + "/indptr.npy");
    m.idx = npy_read<uint32_t>(dir + "/indices.npy");
    std::vector<double> v = npy_read<double>(dir + "/data.npy");
    m.val.resize(v.size());
    for (size_t i = 0; i < v.size(); ++i) {
        if (v[i] < 0 || v[i] != std::floor(v[i])) die("counts must be non-negative integers (raw UMI counts)");
        m.val[i] = (uint32_t)v[i];
    }
    m.n = m.indptr.size() - 1; m.g = n_genes;
    if (m.indptr.back() != m.idx.size() || m.idx.size() != m.val.size()) die("inconsistent CSR arrays in " + dir);
    for (uint32_t i : m.idx) if (i >= n_genes) die("gene index out of range in " + dir);
    return m;
}
inline bool file_exists(const std::string& p) { std::ifstream f(p); return (bool)f; }

// MatrixMarket coordinate file. 10x convention is genes x cells; pass cells_by_genes for the transpose.
inline Csr read_mtx(const std::string& path, size_t n_genes, bool cells_by_genes) {
    FILE* f = std::fopen(path.c_str(), "rb");
    if (!f) die("cannot open " + path);
    std::fseek(f, 0, SEEK_END); long sz = std::ftell(f); std::fseek(f, 0, SEEK_SET);
    std::vector<char> buf((size_t)sz + 1);
    if (std::fread(buf.data(), 1, (size_t)sz, f) != (size_t)sz) die("cannot read " + path);
    std::fclose(f); buf[(size_t)sz] = 0;
    const char* p = buf.data();
    while (*p == '%') { while (*p && *p != '\n') ++p; if (*p) ++p; }
    char* e;
    size_t nr = std::strtoull(p, &e, 10); p = e; size_t nc = std::strtoull(p, &e, 10); p = e; size_t nnz = std::strtoull(p, &e, 10); p = e;
    const size_t cells = cells_by_genes ? nr : nc, genes = cells_by_genes ? nc : nr;
    if (genes != n_genes) die("matrix has " + std::to_string(genes) + " genes but var.tsv lists " + std::to_string(n_genes));
    std::vector<uint32_t> ci(nnz), gi(nnz), v(nnz);
    std::vector<uint64_t> count(cells + 1, 0);
    for (size_t k = 0; k < nnz; ++k) {
        size_t r = std::strtoull(p, &e, 10); p = e; size_t c = std::strtoull(p, &e, 10); p = e; double x = std::strtod(p, &e); p = e;
        if (r < 1 || c < 1 || r > nr || c > nc) die("bad entry in " + path);
        if (x < 0 || x != std::floor(x)) die("counts must be non-negative integers (raw UMI counts)");
        ci[k] = (uint32_t)((cells_by_genes ? r : c) - 1); gi[k] = (uint32_t)((cells_by_genes ? c : r) - 1); v[k] = (uint32_t)x;
        count[ci[k] + 1]++;
    }
    Csr m; m.n = cells; m.g = genes; m.indptr.assign(cells + 1, 0);
    for (size_t i = 0; i < cells; ++i) m.indptr[i + 1] = m.indptr[i] + count[i + 1];
    m.idx.resize(nnz); m.val.resize(nnz);
    std::vector<uint64_t> pos(m.indptr.begin(), m.indptr.end() - 1);
    for (size_t k = 0; k < nnz; ++k) { if (!v[k]) continue; uint64_t q = pos[ci[k]]++; m.idx[q] = gi[k]; m.val[q] = v[k]; }
    // rows may hold explicit zeros or unsorted genes: compact and sort each row
    Csr out; out.n = cells; out.g = genes; out.indptr.assign(1, 0);
    std::vector<std::pair<uint32_t, uint32_t>> row;
    for (size_t i = 0; i < cells; ++i) {
        row.clear();
        for (uint64_t q = m.indptr[i]; q < pos[i]; ++q) row.push_back({m.idx[q], m.val[q]});
        std::sort(row.begin(), row.end());
        for (auto& pr : row) { out.idx.push_back(pr.first); out.val.push_back(pr.second); }
        out.indptr.push_back(out.idx.size());
    }
    return out;
}

// A reference directory holds either the three .npy CSR arrays or a matrix.mtx file.
inline Csr read_counts(const std::string& dir, size_t n_genes, bool cells_by_genes) {
    if (file_exists(dir + "/indptr.npy")) return read_csr_dir(dir, n_genes);
    if (file_exists(dir + "/matrix.mtx")) return read_mtx(dir + "/matrix.mtx", n_genes, cells_by_genes);
    die("no indptr.npy or matrix.mtx in " + dir);
}

inline void write_csr_dir(const std::string& dir, const Csr& m) {
    npy_write(dir + "/indptr.npy", m.indptr);
    npy_write(dir + "/indices.npy", m.idx);
    npy_write(dir + "/data.npy", m.val);
}

inline double now_sec() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}
