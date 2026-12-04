// hemosim: a generative simulator of blood scRNA-seq counts with treatment-versus-control designs. See README.md.
#include "fit.hpp"
#include "sim.hpp"

static const char* USAGE = R"(hemosim - generative scRNA-seq count simulator

  hemosim fit       --in <ref_dir> --out <model_dir> [--cell-type COL] [--sample COL]
                    [--condition COL --control LABEL]
                    [--state-model kernel|mixture] [--bandwidth 0.1] [--genes 2000] [--max-dims 40]
                    [--condition-prior 5] [--donor-prior 5] [--dispersion-scale 0.7]
                    [--threads N] [--seed 1]

  hemosim simulate  --model <model_dir> --out <out_dir> [--design replicate|experiment]
      what is simulated
                    replicate:   the reference's own donors and conditions  [--n-cells N]
                    experiment:  new control and treated donors
                                 [--donors 3] [--cells-per-donor 2000] [--paired] [--donor-sd 1]
                                 [--donor-effects structured|independent]
                                 [--composition TSV(cell_type, fraction)]
                                 [--batches 1] [--batch-sd 0.25]   per-gene batch factors (sd in log2 units), crossed with condition
      treatment effect (experiment)
                    --effects estimated   the fitted effect of --treatment COND (default)
                              shuffled    the fitted effect sizes, moved to other genes of similar expression
                              random      --de-prob 0.1 of genes per cell type, log2 fold change ~ N(0, --de-lfc-sd 1)
                              file:TSV    columns cell_type (or *), gene, log2fc
                              none        a null experiment
                    [--effect-scale 1] [--min-log2fc 0] [--state-shift on|off]
      properties of the cells
                    [--depth 1]             sequencing depth relative to the reference
                    [--latent-scale 1]      strength of cell-to-cell programme variation (0 = none)
                    [--dispersion-scale 1]  gene-level overdispersion (0 = Poisson)
                    [--bandwidth h]         smoothing of the state density, kernel state model
                    [--types A,B,...]       only these cell types
      output        [--mtx] [--latent] [--threads N] [--seed 1]

A reference directory holds obs.tsv (one row per cell, with header), var.tsv (header line, then
one gene per line) and the counts, either as a cells x genes CSR matrix in indptr.npy / indices.npy /
data.npy, or as matrix.mtx (genes x cells as in 10x output; --mtx-cells-by-genes for the transpose).
Output: the same layout, obs.tsv with the cell type, donor, condition and library size of every cell,
and for experiments truth.tsv with the planted effect of every gene in every cell type (batches.tsv for batch factors).
hemosim_io.py converts to and from .h5ad.
)";

int main(int argc, char** argv) {
    if (argc < 2) { std::fputs(USAGE, stderr); return 1; }
    setenv("VECLIB_MAXIMUM_THREADS", "1", 1); setenv("OPENBLAS_NUM_THREADS", "1", 1);      // hemosim does its own threading
    std::string cmd = argv[1];
    std::map<std::string, std::string> a;
    for (int i = 2; i < argc; ++i) {
        std::string k = argv[i];
        if (k.rfind("--", 0) != 0) die("unexpected argument " + k);
        if (k == "--paired" || k == "--mtx" || k == "--mtx-cells-by-genes" || k == "--latent") { a[k] = "1"; continue; }
        if (i + 1 >= argc) die("missing value for " + k);
        a[k] = argv[++i];
    }
    auto get = [&](const char* k, const std::string& dflt) { auto it = a.find(k); if (it == a.end()) return dflt; std::string v = it->second; a.erase(it); return v; };
    auto need = [&](const char* k) { auto it = a.find(k); if (it == a.end()) die(std::string("missing ") + k); std::string v = it->second; a.erase(it); return v; };
    auto num = [&](const char* k, double dflt) { const std::string v = get(k, ""); if (v.empty()) return dflt; try { return std::stod(v); } catch (...) { die(std::string("bad number for ") + k); } return dflt; };
    int rc = 1;
    if (cmd == "fit") {
        FitOpts o;
        o.in = need("--in"); o.out = need("--out");
        o.col_type = get("--cell-type", o.col_type); o.col_sample = get("--sample", o.col_sample);
        o.col_cond = get("--condition", ""); o.control = get("--control", "");
        const std::string sm = get("--state-model", "kernel");
        if (sm != "kernel" && sm != "mixture") die("--state-model must be kernel or mixture");
        o.kde = sm == "kernel"; o.h = num("--bandwidth", o.h);
        o.n_genes = (int)num("--genes", o.n_genes); o.d_max = (int)num("--max-dims", o.d_max); o.min_cells = (size_t)num("--min-cells", (double)o.min_cells);
        o.margin = num("--margin", o.margin); o.theta = num("--theta", o.theta); o.floor = num("--floor", o.floor);
        o.cond_prior = num("--condition-prior", o.cond_prior); o.donor_prior = num("--donor-prior", o.donor_prior);
        o.phi_scale = num("--dispersion-scale", o.phi_scale); o.n_cal = (size_t)num("--calibration-cells", (double)o.n_cal);
        o.svd_passes = (int)num("--svd-passes", o.svd_passes); o.svd_extra = (int)num("--svd-extra", o.svd_extra);
        o.cpc = num("--cells-per-component", o.cpc); o.kmax = (int)num("--max-components", o.kmax);
        o.threads = (int)num("--threads", 0); o.seed = (uint64_t)num("--seed", 1); o.mtx_cells_by_genes = get("--mtx-cells-by-genes", "0") == "1";
        if (o.h < 0 || o.h > 1) die("--bandwidth must be between 0 and 1");
        if (!a.empty()) die("unknown option " + a.begin()->first);
        rc = run_fit(o);
    } else if (cmd == "simulate") {
        SimOpts o;
        o.model = need("--model"); o.out = need("--out");
        o.design = get("--design", o.design); o.n_cells = (size_t)num("--n-cells", 0);
        o.treatment = get("--treatment", ""); o.control = get("--control", ""); o.effects = get("--effects", o.effects);
        o.effect_scale = num("--effect-scale", 1); o.min_log2fc = num("--min-log2fc", 0); o.de_prob = num("--de-prob", o.de_prob); o.de_lfc_sd = num("--de-lfc-sd", o.de_lfc_sd);
        o.donors = (size_t)num("--donors", 3); o.cells_per_donor = (size_t)num("--cells-per-donor", 2000); o.donor_sd = num("--donor-sd", 1);
        o.batches = (size_t)num("--batches", 1); o.batch_sd = num("--batch-sd", o.batch_sd);
        { const std::string de = get("--donor-effects", "structured"); if (de != "structured" && de != "independent") die("--donor-effects must be structured or independent"); o.donor_structured = de == "structured"; }
        o.paired = get("--paired", "0") == "1"; o.composition = get("--composition", ""); o.types = get("--types", "");
        o.state_shift = get("--state-shift", "on") != "off";
        o.depth = num("--depth", 1); o.latent_scale = num("--latent-scale", 1); o.dispersion_scale = num("--dispersion-scale", 1); o.bandwidth = num("--bandwidth", -1);
        o.write_mtx = get("--mtx", "0") == "1"; o.write_latent = get("--latent", "0") == "1";
        o.threads = (int)num("--threads", 0); o.seed = (uint64_t)num("--seed", 1);
        if (o.depth <= 0) die("--depth must be positive");
        if (!a.empty()) die("unknown option " + a.begin()->first);
        rc = run_simulate(o);
    } else { std::fputs(USAGE, stderr); }
    return rc;
}
