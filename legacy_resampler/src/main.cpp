// hemosim: fast reference-anchored simulation of blood scRNA-seq counts with planted
// treatment effects. See README.md.
#include "sim.hpp"

static const char* USAGE = R"(hemosim - reference-anchored scRNA-seq count simulator

  hemosim fit       --in <ref_dir> --out <model_dir> [--cell-type COL] [--sample COL]
                    [--condition COL --control LABEL] [--k 16] [--genes 2000]
                    [--m 4] [--kernel 0.25] [--anchor-cap 0.5] [--anchor-cap-far 0.5] [--restore 0.5] [--residual on|off]
                    [--effect-shrink 3] [--threads N] [--seed 1]
  hemosim simulate  --model <model_dir> --out <out_dir> [--design replicate|planted]
                    [--n-cells N] [--depth 1.0] [--molecules exclusive|independent] [--balance 12]
                    planted: --treatment COND [--effects estimated|shuffled|none|file:TSV]
                             [--effect-scale 1] [--min-log2fc 0] [--donors 3] [--cells-per-donor 2000]
                             [--donor-sd 1] [--paired]
                    [--threads N] [--seed 1]

A reference directory holds obs.tsv (one row per cell, with header), var.tsv (header
line, then one gene per line) and the counts, either as a cells x genes CSR matrix in
indptr.npy / indices.npy / data.npy, or as matrix.mtx (genes x cells as in 10x output;
add --mtx-cells-by-genes for the transpose). Output is written as .npy arrays; add
--mtx to simulate for a matrix.mtx copy. hemosim_io.py converts to and from .h5ad.
)";

int main(int argc, char** argv) {
    if (argc < 2) { std::fputs(USAGE, stderr); return 1; }
    std::string cmd = argv[1];
    std::map<std::string, std::string> a;
    for (int i = 2; i < argc; ++i) {
        std::string k = argv[i];
        if (k.rfind("--", 0) != 0) die("unexpected argument " + k);
        if (k == "--paired" || k == "--mtx" || k == "--mtx-cells-by-genes") { a[k] = "1"; continue; }
        if (i + 1 >= argc) die("missing value for " + k);
        a[k] = argv[++i];
    }
    auto get = [&](const char* k, const std::string& dflt) { auto it = a.find(k); if (it == a.end()) return dflt; std::string v = it->second; a.erase(it); return v; };
    auto need = [&](const char* k) { auto it = a.find(k); if (it == a.end()) die(std::string("missing ") + k); std::string v = it->second; a.erase(it); return v; };
    int rc = 1;
    if (cmd == "fit") {
        FitOpts o;
        o.in = need("--in"); o.out = need("--out");
        o.col_type = get("--cell-type", o.col_type); o.col_sample = get("--sample", o.col_sample);
        o.col_cond = get("--condition", ""); o.control = get("--control", "");
        o.K = std::stoi(get("--k", "16")); o.n_genes = std::stoi(get("--genes", "2000"));
        o.d_max = std::stoi(get("--max-dims", "40")); o.min_cells = std::stoull(get("--min-cells", "30")); o.min_stratum = std::stoull(get("--min-stratum", "50"));
        o.effect_shrink = std::stod(get("--effect-shrink", "3")); o.margin = std::stod(get("--margin", "1.1"));
        o.m = std::stoi(get("--m", "4")); o.alpha = std::stod(get("--alpha", "1")); o.kernel = std::stod(get("--kernel", "0.25"));
        o.anchor_cap = std::stod(get("--anchor-cap", "0.5")); o.anchor_cap_far = std::stod(get("--anchor-cap-far", "0.5")); o.phi_max = std::stod(get("--max-dispersion", "3"));
        o.residual = get("--residual", "on") != "off"; o.burst = std::stod(get("--burst-threshold", "0.15")); o.phi_scale = std::stod(get("--dispersion-scale", "0.3"));
        o.threads = std::stoi(get("--threads", "0")); o.seed = std::stoull(get("--seed", "1"));
        o.restore = std::stod(get("--restore", "0.5")); o.mtx_cells_by_genes = get("--mtx-cells-by-genes", "0") == "1"; o.cross_penalty = std::stod(get("--cross-sample-penalty", "-1"));
        if (o.K < 1 || o.K > 63) die("--k must be between 1 and 63");
        if (!a.empty()) die("unknown option " + a.begin()->first);
        rc = run_fit(o);
    } else if (cmd == "simulate") {
        SimOpts o;
        o.model = need("--model"); o.out = need("--out");
        o.design = get("--design", o.design); o.n_cells = std::stoull(get("--n-cells", "0"));
        o.depth = std::stod(get("--depth", "1"));
        o.treatment = get("--treatment", ""); o.control = get("--control", ""); o.effects = get("--effects", o.effects);
        o.effect_scale = std::stod(get("--effect-scale", "1")); o.donors = std::stoull(get("--donors", "3"));
        o.cells_per_donor = std::stoull(get("--cells-per-donor", "2000")); o.donor_sd = std::stod(get("--donor-sd", "1"));
        o.exclusive = get("--molecules", "exclusive") != "independent"; o.balance = std::stod(get("--balance", "12")); o.paired = get("--paired", "0") == "1"; o.write_mtx = get("--mtx", "0") == "1"; o.min_log2fc = std::stod(get("--min-log2fc", "0"));
        o.threads = std::stoi(get("--threads", "0")); o.seed = std::stoull(get("--seed", "1"));
        if (!a.empty()) die("unknown option " + a.begin()->first);
        rc = run_simulate(o);
    } else { std::fputs(USAGE, stderr); }
    return rc;
}
