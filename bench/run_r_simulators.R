# Run one R simulator on the fit half of a benchmark.
#   Rscript run_r_simulators.R <benchmark> <method>
# Methods: sparsim, sparsim_repaired, splat, scdesign3, zinbwave, muscat, scdesign2, spsimseq, symsim, scmultisim
# Every method gets the same counts and the same labels (`sim_label`: cell type x mouse
# where that has >= 20 cells) and simulates one cell per fit cell with that cell's labels.
suppressMessages({library(Matrix)})
args <- commandArgs(trailingOnly = TRUE)
bench <- args[1]; method <- args[2]
dir <- file.path(path.expand("~/sparsim-data/bench"), bench)
A <- as(readMM(file.path(dir, "for_r", "A.mtx")), "CsparseMatrix")
obs <- read.csv(file.path(dir, "for_r", "obs.csv"), row.names = 1, check.names = FALSE)
genes <- readLines(file.path(dir, "for_r", "genes.txt"))
rownames(A) <- genes; colnames(A) <- paste0("c", seq_len(ncol(A)))
SEED <- 20261201; set.seed(SEED)
t0 <- Sys.time()
groups <- split(seq_len(ncol(A)), obs$sim_label)

if (method %in% c("sparsim", "sparsim_repaired")) {
  suppressMessages(library(SPARSim))
  D <- as.matrix(A); storage.mode(D) <- "double"
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = D))
  sf <- tryCatch(SingleCellExperiment::sizeFactors(scran::computeSumFactors(sce, sizes = seq(20, 100, 5), positive = FALSE)), error = function(e) NULL)
  if (is.null(sf) || any(sf <= 0)) sf <- colSums(D) / mean(colSums(D))
  norm <- t(t(D) / sf)
  invisible(capture.output(params <- SPARSim_estimate_parameter_from_data(D, norm, groups)))
  if (method == "sparsim_repaired") {
    params <- lapply(seq_along(params), function(i) {
      d <- D[, groups[[i]], drop = FALSE]; L <- colSums(d); p <- rowSums(d) / sum(d)
      ss <- rowSums(d^2) - 2 * p * as.vector(d %*% L) + p^2 * sum(L^2)
      phi <- (ss - p * sum(L)) / (p^2 * sum(L^2)); phi[!is.finite(phi) | phi < 0] <- 0
      q <- params[[i]]; q$variability[] <- phi; q })
  }
  invisible(capture.output(sim <- SPARSim_simulation(params, gene_expr_simulation_seed = SEED, count_data_simulation_seed = SEED)))
  S <- sim$count_matrix[, colnames(A)]
} else if (method == "splat") {
  suppressMessages(library(splatter))
  S <- matrix(0L, nrow(A), ncol(A), dimnames = dimnames(A))
  for (g in names(groups)) {
    d <- as.matrix(A[, groups[[g]], drop = FALSE])
    keep <- rowSums(d) > 0
    p <- tryCatch(splatEstimate(d[keep, , drop = FALSE]), error = function(e) NULL)
    if (is.null(p)) next
    s <- splatSimulate(p, verbose = FALSE, seed = SEED)
    # Splat draws its own gene means, so match simulated genes to real genes by expression rank.
    cs <- counts(s); o_real <- order(rowSums(d[keep, , drop = FALSE])); o_sim <- order(rowSums(cs))
    m <- matrix(0L, sum(keep), ncol(d)); m[o_real, ] <- as.matrix(cs)[o_sim, ]
    S[keep, groups[[g]]] <- m
  }
} else if (method == "scdesign3") {
  # WARNING: as configured below (10 workers, 44-level label in both formulas, 4,000 genes) this
  # exhausted 64 GB and froze the machine twice on 2026-12-01. Run only with R_MAX_VSIZE set
  # (e.g. R_MAX_VSIZE=16Gb) so R fails cleanly, and with n_cores = 1.
  if (Sys.getenv("R_MAX_VSIZE") == "") stop("refusing to run scDesign3 without R_MAX_VSIZE set; see the comment above")
  suppressMessages(library(scDesign3))
  ng <- suppressWarnings(as.integer(Sys.getenv("SCD3_GENES", "0")))
  if (!is.na(ng) && ng > 0 && ng < nrow(A)) {      # memory-scaling test on the most expressed genes only
    A <- A[order(-Matrix::rowSums(A))[seq_len(ng)], ]; genes <- rownames(A)
  }
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = A),
           colData = data.frame(sim_label = factor(obs$sim_label), cell_type = factor(obs$cell_type), row.names = colnames(A)))
  res <- scdesign3(sce = sce, assay_use = "counts", celltype = "sim_label", pseudotime = NULL, spatial = NULL, other_covariates = NULL,
                   mu_formula = "sim_label", sigma_formula = "sim_label", family_use = "nb", n_cores = 1, usebam = FALSE,
                   corr_formula = "cell_type", copula = "gaussian", DT = TRUE, pseudo_obs = FALSE, return_model = FALSE, nonzerovar = FALSE)
  S <- res$new_count; colnames(S) <- colnames(A)
} else if (method == "zinbwave") {
  suppressMessages({library(zinbwave); library(BiocParallel)})
  X <- model.matrix(~ factor(obs$sim_label))
  fit <- zinbFit(as.matrix(A), X = X, K = 10, BPPARAM = MulticoreParam(as.integer(Sys.getenv("ZINB_CORES", "4"))), verbose = FALSE)
  S <- zinbSim(fit, seed = SEED)$counts; dimnames(S) <- dimnames(A)
} else if (method == "muscat") {
  suppressMessages({library(muscat); library(SingleCellExperiment)})
  # muscat simulates from one reference group at a time, so each condition is its own reference.
  # It renames genes, clusters and samples, so its output is mapped back through its metadata, and
  # it is given the reference's cell type proportions (a first call with the same seed reveals
  # which reference cluster each simulated cluster stands for).
  parts <- list(); new_obs <- list()
  for (cond in unique(obs$condition)) {
    ix <- which(obs$condition == cond)
    sce <- SingleCellExperiment(assays = list(counts = A[, ix]), colData = data.frame(cluster_id = factor(obs$cell_type[ix]),
             sample_id = factor(obs$sample[ix]), group_id = factor(cond), row.names = colnames(A)[ix]))
    # prepSim drops clusters and samples until every cluster x sample has min_size cells. On patchy
    # designs that leaves too few samples, so the threshold is relaxed step by step.
    ref <- NULL
    for (ms in list(5, 1, NULL)) {
      ref <- tryCatch(prepSim(sce, min_count = 0, min_cells = 0, min_genes = 0, min_size = ms, verbose = FALSE), error = function(e) NULL)
      if (!is.null(ref)) { cat(sprintf("muscat %s: min_size=%s keeps %d clusters, %d samples, %d of %d cells\n", cond, format(ms), nlevels(ref$cluster_id), nlevels(ref$sample_id), ncol(ref), length(ix))); break }
    }
    if (is.null(ref)) stop("prepSim failed for condition ", cond)
    nk <- nlevels(ref$cluster_id); ns <- nlevels(ref$sample_id)
    kp <- table(ref$cluster_id) / ncol(ref)
    run <- function(probs) { set.seed(SEED); simData(ref, nc = length(ix), ns = ns, nk = nk, p_dd = c(1, 0, 0, 0, 0, 0), probs = probs, paired = FALSE, force = TRUE) }
    kids <- metadata(run(list(NULL, NULL, c(1, 0))))$ref_kids
    sim <- run(list(as.numeric(kp[kids]), NULL, c(1, 0)))
    md <- metadata(sim); stopifnot(identical(md$ref_kids, kids))
    gi <- unique(md$gene_info[, c("gene", "sim_gene")])
    cs <- counts(sim); m <- match(rownames(cs), gi$gene)
    full <- Matrix(0, nrow(A), ncol(cs), sparse = TRUE, dimnames = list(genes, colnames(cs)))
    agg <- rowsum(as.matrix(cs), as.character(gi$sim_gene[m]))
    full[rownames(agg), ] <- agg
    parts[[cond]] <- full
    new_obs[[cond]] <- data.frame(cell_type = unname(md$ref_kids[as.character(sim$cluster_id)]),
                                  sample = unname(md$ref_sids[sub("\\..*", "", as.character(sim$sample_id)), 1]), condition = cond)
  }
  S <- do.call(cbind, parts); obs <- do.call(rbind, new_obs); colnames(S) <- rownames(obs) <- paste0("m", seq_len(ncol(S)))
} else if (method %in% c("scdesign2", "spsimseq", "symsim", "scmultisim")) {
  # scDesign2 (Gaussian copula, count marginals) and SPsimSeq (semi-parametric marginals, Gaussian
  # copula): one model per label, like Splat. Labels are fitted in a few forked workers; each
  # worker only holds one label's dense matrix.
  # SymSim and scMultiSim are not fitted to a reference in the same sense. SymSim: its own
  # BestMatchParams picks, per label, the parameter set whose summary statistics are closest to
  # the label's counts. scMultiSim: one population per label from its example gene regulatory
  # network, with capture efficiency set so that the mean library size matches the label's.
  # Both simulate anonymous genes, which are mapped to real genes by expression rank (as for Splat).
  suppressMessages({library(parallel); if (method == "scdesign2") library(scDesign2) else if (method == "spsimseq") library(SPsimSeq) else if (method == "symsim") library(SymSim) else library(scMultiSim)})
  by_rank <- function(cs, d, keep) {      # put simulated genes on real genes of the same expression rank
    out <- matrix(0L, nrow(d), ncol(d)); m <- matrix(0L, sum(keep), ncol(d))
    m[order(rowSums(d[keep, , drop = FALSE])), ] <- as.integer(round(as.matrix(cs)[order(rowSums(cs)), , drop = FALSE]))
    out[keep, ] <- m; out
  }
  one <- function(g) {
    set.seed(SEED + match(g, names(groups)))
    d <- as.matrix(A[, groups[[g]], drop = FALSE]); out <- matrix(0L, nrow(d), ncol(d))
    if (method == "scdesign2") {
      colnames(d) <- rep(g, ncol(d))
      fit <- fit_model_scDesign2(d, g, sim_method = "copula", ncores = 1)
      s <- simulate_count_scDesign2(fit, ncol(d), sim_method = "copula")
      out[] <- as.integer(round(s))
    } else if (method == "symsim") {
      keep <- rowSums(d) > 0
      best <- BestMatchParams("UMI", d[keep, , drop = FALSE], tempfile(fileext = ".pdf"), n_optimal = 1)
      invisible(capture.output(tr <- SimulateTrueCounts(ncells_total = ncol(d), ngenes = sum(keep), evf_type = "one.population", randseed = SEED,
                               Sigma = best$Sigma, gene_effects_sd = best$gene_effects_sd, gene_effect_prob = best$gene_effect_prob,
                               scale_s = best$scale_s, prop_hge = best$prop_hge, mean_hge = best$mean_hge)))
      data(gene_len_pool, package = "SymSim", envir = environment()); gl <- sample(gene_len_pool, sum(keep), replace = sum(keep) > length(gene_len_pool))
      invisible(capture.output(ob <- True2ObservedCounts(true_counts = tr$counts, meta_cell = tr$cell_meta, protocol = "UMI", alpha_mean = best$alpha_mean,
                               alpha_sd = best$alpha_sd, gene_len = gl, depth_mean = best$depth_mean, depth_sd = best$depth_sd)))
      cs <- ob$counts; if (is.list(cs)) cs <- cs[[1]]
      out <- by_rank(cs, d, keep)
    } else if (method == "scmultisim") {
      keep <- rowSums(d) > 0
      data(GRN_params_100, package = "scMultiSim", envir = environment())
      invisible(capture.output(res <- sim_true_counts(list(GRN = GRN_params_100, num.cells = ncol(d), num.genes = sum(keep), tree = Phyla1(), discrete.cif = TRUE,
                               do.velocity = FALSE, rand.seed = SEED + match(g, names(groups))))))
      alpha <- min(0.9, mean(colSums(d)) / mean(colSums(res$counts)))          # capture efficiency that gives the label's mean library size
      invisible(capture.output(add_expr_noise(res, protocol = "UMI", alpha_mean = alpha, alpha_sd = alpha / 5)))
      cs <- res$counts_obs; if (is.list(cs)) cs <- cs$counts
      out <- by_rank(cs, d, keep)
    } else {
      keep <- rowSums(d > 0) >= 3
      r <- SPsimSeq(n.sim = 1, s.data = d[keep, , drop = FALSE], n.genes = sum(keep), pDE = 0, tot.samples = ncol(d), model.zero.prob = TRUE,
                    genewiseCor = TRUE, result.format = "list", return.details = FALSE, verbose = FALSE)[[1]]
      # SPsimSeq renames genes; rowData$source.ID says which input gene each row was drawn from
      out[match(r$rowData$source.ID, rownames(d)), ] <- as.integer(round(r$counts))
    }
    out
  }
  res <- mclapply(names(groups), function(g) tryCatch(one(g), error = function(e) conditionMessage(e)),
                  mc.cores = as.integer(Sys.getenv("R_CORES", "4")), mc.preschedule = FALSE)
  S <- matrix(0L, nrow(A), ncol(A), dimnames = dimnames(A)); failed <- 0
  for (i in seq_along(res)) { if (is.matrix(res[[i]])) S[, groups[[i]]] <- res[[i]] else { failed <- failed + 1; cat("label failed:", names(groups)[i], "-", substr(paste(res[[i]], collapse = " "), 1, 120), "\n") } }
  cat(sprintf("%s: %d of %d labels failed\n", method, failed, length(groups)))
} else stop("unknown method")

secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
out <- file.path(dir, paste0("r_", method)); dir.create(out, showWarnings = FALSE)
writeMM(Matrix(S, sparse = TRUE), file.path(out, "S.mtx"))
write.csv(obs[, c("cell_type", "sample", "condition")], file.path(out, "obs.csv"))
writeLines(sprintf("%.2f", secs), file.path(out, "seconds.txt"))
cat(sprintf("%s / %s: %d cells, %.1f s (fit + simulate)\n", bench, method, ncol(S), secs))
