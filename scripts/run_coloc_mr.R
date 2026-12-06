#!/usr/bin/env Rscript
# Coloc + MR + HEIDI pipeline: UKB-PPP cis-pQTLs vs any outcome trait
# (whatever prepare_coloc_mr_inputs.py was pointed at).
#
# Inputs:  <input-dir>/<protein>.csv + <input-dir>/_manifest.csv, written by
#          scripts/prepare_coloc_mr_inputs.py
# Outputs: <results-dir>/coloc_results.csv, mr_results.csv, heidi_results.csv,
#          summary_table.csv, coloc_and_mr_hits.csv,
#          <results-dir>/plots/<protein>_regional.png, *_mr_scatter.png, *_heidi_plot.png
#
# Usage:
#   env PATH="/opt/homebrew/bin:/opt/homebrew/sbin:/usr/bin:/bin:/usr/sbin:/sbin" \
#     Rscript run_coloc_mr.R --input-dir db/coloc_mr_inputs/gscan_drinksperweek \
#       --outcome-name DrinksPerWeek --outcome-id GSCAN_DPW
#
# (the PATH override matters - see gotcha #4 in docs/gscan_coloc_mr_pipeline.md)
#
# --direction forward (default): protein (cis-pQTL instruments) -> outcome trait.
# --direction reverse: outcome trait (genome-wide-significant instruments,
#   clumped, restricted to this protein's cis window) -> protein. This is a
#   locus-restricted reverse MR, not a genome-wide trans scan - see docs.
# HEIDI is always anchored on the protein's own top cis-pQTL SNP regardless of
# --direction, matching standard SMR/HEIDI convention (it tests whether that
# pQTL signal and the outcome signal share one causal variant - a question
# that doesn't depend on which way MR is being run).
#
# --window-sizes "150000,500000,1000000" (optional): run a window-size
#   sensitivity sweep instead of a single window. Comma-separated bp radii;
#   the smallest is "primary" (drives coloc_results.csv/mr_results.csv/
#   heidi_results.csv/summary_table.csv/plots, unchanged from single-window
#   mode); every radius (primary included) also gets a lightweight (no-plot)
#   coloc+MR+HEIDI pass written to window_sensitivity.csv. Requires the
#   input-dir to have been extracted (prepare_coloc_mr_inputs.py
#   --cis-window-bp) at >= max(--window-sizes), and gene_start/gene_end
#   columns in each protein's CSV (both true of current prepare_coloc_mr_inputs.py).

suppressMessages({
  library(coloc)
  library(TwoSampleMR)
  library(ieugwasr)
  library(data.table)
  library(ggplot2)
  library(dplyr)
  library(CompQuadForm)
})

# --- args ---------------------------------------------------------------
parse_args <- function() {
  raw <- commandArgs(trailingOnly = TRUE)
  a <- list(outcome_name = "Outcome", outcome_id = NULL, results_dir = NULL,
            coloc_pp4_cut = 0.8, clump_r2 = 0.001, clump_kb = 1000,
            outcome_type = "quant", outcome_case_fraction = NULL,
            direction = "forward", window_sizes = NULL,
            shard_index = "1", shard_count = "1")
  i <- 1
  while (i <= length(raw)) {
    key <- sub("^--", "", raw[i])
    key <- gsub("-", "_", key)
    a[[key]] <- raw[i + 1]
    i <- i + 2
  }
  if (is.null(a$input_dir)) stop("--input-dir is required (output of prepare_coloc_mr_inputs.py)")
  if (is.null(a$outcome_id)) a$outcome_id <- toupper(gsub("[^A-Za-z0-9]+", "_", a$outcome_name))
  if (is.null(a$results_dir)) a$results_dir <- file.path("/Volumes/Elements/protein_PPP/db/results", basename(a$input_dir))
  a$coloc_pp4_cut <- as.numeric(a$coloc_pp4_cut)
  a$clump_r2 <- as.numeric(a$clump_r2)
  a$clump_kb <- as.numeric(a$clump_kb)
  if (!a$outcome_type %in% c("quant", "cc")) stop("--outcome-type must be 'quant' or 'cc'")
  if (a$outcome_type == "cc" && is.null(a$outcome_case_fraction))
    stop("--outcome-type cc requires --outcome-case-fraction <cases/(cases+controls)>")
  if (!is.null(a$outcome_case_fraction)) a$outcome_case_fraction <- as.numeric(a$outcome_case_fraction)
  if (!a$direction %in% c("forward", "reverse")) stop("--direction must be 'forward' or 'reverse'")
  if (!is.null(a$window_sizes)) {
    a$window_sizes <- sort(as.numeric(strsplit(a$window_sizes, ",")[[1]]))
    if (any(is.na(a$window_sizes)) || length(a$window_sizes) < 2)
      stop("--window-sizes must be 2+ comma-separated bp radii, e.g. 150000,500000,1000000")
  }
  a$shard_index <- as.integer(a$shard_index); a$shard_count <- as.integer(a$shard_count)
  if (a$shard_index < 1 || a$shard_index > a$shard_count) stop("--shard-index must be between 1 and --shard-count")
  a
}
args <- parse_args()

INPUT_DIR   <- args$input_dir
RESULTS_DIR <- args$results_dir
PLOTS_DIR   <- file.path(RESULTS_DIR, "plots")
LD_BFILE    <- "/Volumes/Elements/protein_PPP/ld_reference/EUR"
PLINK_BIN   <- genetics.binaRies::get_plink_binary()  # PLINK 1.9 - matches ieugwasr's clump-output parser

OUTCOME_NAME  <- args$outcome_name
OUTCOME_ID    <- args$outcome_id
GWS_LOG10P    <- -log10(5e-8)   # genome-wide significance floor for MR instruments
COLOC_PP4_CUT <- args$coloc_pp4_cut
CLUMP_R2      <- args$clump_r2
CLUMP_KB      <- args$clump_kb
OUTCOME_TYPE  <- args$outcome_type            # "quant" or "cc" - passed to coloc.abf's dataset2
OUTCOME_S     <- args$outcome_case_fraction   # case fraction, required (and only used) when OUTCOME_TYPE=="cc"
DIRECTION     <- args$direction               # "forward" (protein->outcome) or "reverse" (outcome->protein)
WINDOW_SIZES  <- args$window_sizes             # NULL, or sorted numeric vector of bp radii for a sensitivity sweep
PRIMARY_WINDOW <- if (!is.null(WINDOW_SIZES)) WINDOW_SIZES[1] else NA_real_
# When set, the input CSVs must already have been extracted at (or beyond) the
# widest radius here - run_window() subsets the already-pulled data per window
# rather than re-querying the catalog, so max(WINDOW_SIZES) must be <= the
# --cis-window-bp used in prepare_coloc_mr_inputs.py for this input-dir.

# HEIDI settings (standard SMR/HEIDI defaults)
HEIDI_R2_MIN  <- 0.05
HEIDI_R2_MAX  <- 0.90
HEIDI_MAX_SNP <- 20   # total incl. top
HEIDI_MIN_SNP <- 3    # total incl. top - need >=2 others or HEIDI is not computed

cat(sprintf("input:  %s\noutput: %s\noutcome: %s (%s), type=%s%s\ndirection: %s\n\n",
            INPUT_DIR, RESULTS_DIR, OUTCOME_NAME, OUTCOME_ID, OUTCOME_TYPE,
            if (OUTCOME_TYPE == "cc") sprintf(" (case fraction=%.4f)", OUTCOME_S) else "", DIRECTION))

dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(PLOTS_DIR, showWarnings = FALSE, recursive = TRUE)

manifest <- fread(file.path(INPUT_DIR, "_manifest.csv"))
if (nrow(manifest) == 0) stop("_manifest.csv is empty - nothing to run")

# --shard-index/--shard-count: every protein's analysis is fully independent,
# so N shards run as N separate processes is a safe, close-to-linear speedup
# on a multi-core machine (see run_triangulation.R's identical pattern - this
# single-window/window-sweep pQTL-disease stage was the slowest single step
# in practice, ~5.5h unsharded for 805 proteins x 3 windows on one core).
N_TOTAL_PROTEINS <- nrow(manifest)
SHARD_INDEX <- args$shard_index; SHARD_COUNT <- args$shard_count
if (SHARD_INDEX > N_TOTAL_PROTEINS) {
  # more shards than proteins - nothing for this one to do
  cat(sprintf("Shard %d/%d: no proteins (only %d total)\n", SHARD_INDEX, SHARD_COUNT, N_TOTAL_PROTEINS))
  quit(save = "no", status = 0)
}
if (SHARD_COUNT > 1) {
  manifest <- manifest[seq(SHARD_INDEX, N_TOTAL_PROTEINS, by = SHARD_COUNT), ]
  cat(sprintf("Shard %d/%d: %d of %d proteins\n", SHARD_INDEX, SHARD_COUNT, nrow(manifest), N_TOTAL_PROTEINS))
}

# --- coloc ----------------------------------------------------------------
run_coloc <- function(d) {
  d1 <- list(beta = d$beta_exposure, varbeta = d$se_exposure^2, N = d$n_exposure[1],
             MAF = pmin(d$eaf_exposure, 1 - d$eaf_exposure), type = "quant", snp = d$rsid)
  d2 <- list(beta = d$beta_outcome, varbeta = d$se_outcome^2, N = d$n_outcome[1],
             MAF = pmin(d$eaf_outcome, 1 - d$eaf_outcome), type = OUTCOME_TYPE, snp = d$rsid)
  if (OUTCOME_TYPE == "cc") d2$s <- OUTCOME_S
  res <- coloc.abf(dataset1 = d1, dataset2 = d2)
  as.list(res$summary)
}

# --- MR instrument selection + harmonisation ------------------------------
clump_instruments <- function(d) {
  pcol <- if (DIRECTION == "forward") "log10p_exposure" else "log10p_outcome"
  gws <- d[d[[pcol]] >= GWS_LOG10P, ]
  if (nrow(gws) <= 1) return(gws)
  pvals <- if (DIRECTION == "forward") 10^(-gws$log10p_exposure) else gws$pval_outcome
  cd <- data.frame(rsid = gws$rsid, pval = pvals)
  kept <- tryCatch({
    ieugwasr::ld_clump(cd, clump_kb = CLUMP_KB, clump_r2 = CLUMP_R2,
                        plink_bin = PLINK_BIN, bfile = LD_BFILE)
  }, error = function(e) { message("ld_clump failed (", e$message, "); keeping single top SNP"); NULL })
  if (is.null(kept)) gws[which.max(gws[[pcol]]), ] else gws[gws$rsid %in% kept$rsid, ]
}

run_mr <- function(d, instruments, protein_id, symbol) {
  if (nrow(instruments) == 0) return(NULL)
  if (DIRECTION == "forward") {
    exp_dat <- data.frame(
      SNP = instruments$rsid, beta.exposure = instruments$beta_exposure,
      se.exposure = instruments$se_exposure, effect_allele.exposure = instruments$effect_allele,
      other_allele.exposure = instruments$other_allele, eaf.exposure = instruments$eaf_exposure,
      pval.exposure = 10^(-instruments$log10p_exposure), exposure = symbol, id.exposure = protein_id
    )
    out_dat <- data.frame(
      SNP = instruments$rsid, beta.outcome = instruments$beta_outcome,
      se.outcome = instruments$se_outcome, effect_allele.outcome = instruments$effect_allele,
      other_allele.outcome = instruments$other_allele, eaf.outcome = instruments$eaf_outcome,
      pval.outcome = instruments$pval_outcome, outcome = OUTCOME_NAME, id.outcome = OUTCOME_ID
    )
  } else {
    # reverse: outcome trait is the exposure, protein is the outcome
    exp_dat <- data.frame(
      SNP = instruments$rsid, beta.exposure = instruments$beta_outcome,
      se.exposure = instruments$se_outcome, effect_allele.exposure = instruments$effect_allele,
      other_allele.exposure = instruments$other_allele, eaf.exposure = instruments$eaf_outcome,
      pval.exposure = instruments$pval_outcome, exposure = OUTCOME_NAME, id.exposure = OUTCOME_ID
    )
    out_dat <- data.frame(
      SNP = instruments$rsid, beta.outcome = instruments$beta_exposure,
      se.outcome = instruments$se_exposure, effect_allele.outcome = instruments$effect_allele,
      other_allele.outcome = instruments$other_allele, eaf.outcome = instruments$eaf_exposure,
      pval.outcome = 10^(-instruments$log10p_exposure), outcome = symbol, id.outcome = protein_id
    )
  }
  harm <- harmonise_data(exp_dat, out_dat, action = 1)
  methods <- if (nrow(harm) == 1) "mr_wald_ratio"
             else if (nrow(harm) == 2) "mr_ivw"
             else c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
  res <- mr(harm, method_list = methods)
  list(harm = harm, res = res)
}

# --- HEIDI ------------------------------------------------------------------
# SMR-style ratio (Wald ratio) and its variance via the standard delta-method
# approximation for a ratio of two independently-estimated betas.
bxy_stats <- function(beta_exp, se_exp, beta_out, se_out) {
  bxy <- beta_out / beta_exp
  var_bxy <- (se_out^2 / beta_exp^2) + (beta_out^2 * se_exp^2 / beta_exp^4)
  data.frame(bxy = bxy, se_bxy = sqrt(pmax(var_bxy, 0)))
}

# Signed pairwise LD (r, not r^2) among a set of rsids, aligned to OUR own
# effect_allele/other_allele convention (the 1000G reference panel's own A1/A2
# assignment is arbitrary and unrelated to any particular GWAS's allele
# coding, so every SNP's correlation must be sign-corrected or dropped).
get_ld_matrix <- function(rsids, effect_allele, other_allele) {
  tmp <- tempfile()
  writeLines(unique(rsids), paste0(tmp, ".snplist"))
  suppressWarnings(system2(PLINK_BIN,
    c("--bfile", LD_BFILE, "--extract", paste0(tmp, ".snplist"),
      "--r", "square", "--make-just-bim", "--memory", "2000", "--threads", "1", "--out", tmp),
    stdout = FALSE, stderr = FALSE))
  bim_path <- paste0(tmp, ".bim"); ld_path <- paste0(tmp, ".ld")
  on.exit(unlink(paste0(tmp, c(".snplist", ".bim", ".ld", ".fam", ".log", ".nosex"))), add = TRUE)
  if (!file.exists(bim_path) || !file.exists(ld_path)) return(NULL)
  bim <- fread(bim_path, header = FALSE, col.names = c("chr", "rsid", "cm", "pos", "a1", "a2"))
  if (anyDuplicated(bim$rsid)) bim <- bim[!duplicated(bim$rsid), ]
  R <- as.matrix(fread(ld_path, header = FALSE))
  R <- R[seq_len(nrow(bim)), seq_len(nrow(bim)), drop = FALSE]
  if (nrow(bim) < 2) return(NULL)

  idx <- match(bim$rsid, rsids)
  ea <- effect_allele[idx]; oa <- other_allele[idx]
  sign_mult <- ifelse(bim$a1 == ea, 1, ifelse(bim$a1 == oa, -1, NA))
  usable <- !is.na(sign_mult)
  if (sum(usable) < 2) return(NULL)

  bim <- bim[usable, ]; sign_mult <- sign_mult[usable]; R <- R[usable, usable, drop = FALSE]
  R_aligned <- sweep(sweep(R, 1, sign_mult, "*"), 2, sign_mult, "*")
  diag(R_aligned) <- 1
  list(rsid = bim$rsid, R = R_aligned)
}

# r^2 of every SNP with the top SNP only, in reference-panel order, keeping the
# same allele-matched SNPs get_ld_matrix() would. Avoids building the full
# n x n matrix for a whole window, which exhausted memory/disk on large runs.
get_r2_with_top <- function(lead_rsid, rsids, effect_allele, other_allele) {
  tmp <- tempfile()
  writeLines(unique(rsids), paste0(tmp, ".snplist"))
  on.exit(unlink(paste0(tmp, c(".snplist", ".bim", ".ld", ".fam", ".log", ".nosex"))), add = TRUE)
  suppressWarnings(system2(PLINK_BIN,
    c("--bfile", LD_BFILE, "--extract", paste0(tmp, ".snplist"), "--memory", "2000", "--threads", "1",
      "--r2", "--ld-snp", lead_rsid, "--ld-window-kb", "100000",
      "--ld-window", "9999999", "--ld-window-r2", "0", "--make-just-bim", "--out", tmp),
    stdout = FALSE, stderr = FALSE))
  bim_path <- paste0(tmp, ".bim"); ld_path <- paste0(tmp, ".ld")
  if (!file.exists(bim_path) || !file.exists(ld_path)) return(NULL)
  bim <- fread(bim_path, header = FALSE, col.names = c("chr", "rsid", "cm", "pos", "a1", "a2"))
  if (anyDuplicated(bim$rsid)) bim <- bim[!duplicated(bim$rsid), ]
  idx <- match(bim$rsid, rsids)
  bim <- bim[which(bim$a1 == effect_allele[idx] | bim$a1 == other_allele[idx]), ]
  if (nrow(bim) < 2) return(NULL)
  ld <- fread(ld_path)
  data.frame(rsid = bim$rsid, r2 = ld$R2[match(bim$rsid, ld$SNP_B)])
}

run_heidi <- function(d, lead_rsid, symbol) {
  empty <- list(pvalue = NA_real_, nsnp = NA_integer_, plot_data = NULL)
  top_row <- d[d$rsid == lead_rsid, ][1, ]
  if (is.na(top_row$rsid[1])) return(empty)

  pool <- d[d$rsid != lead_rsid & !is.na(d$beta_exposure) & !is.na(d$beta_outcome) &
              !is.na(d$effect_allele) & !is.na(d$other_allele), ]
  if (nrow(pool) < HEIDI_MIN_SNP - 1) return(empty)

  # first pass: r2 of every candidate SNP vs top, to select the HEIDI SNP set
  all_rsids <- c(lead_rsid, pool$rsid)
  ld0 <- get_r2_with_top(lead_rsid, all_rsids, c(top_row$effect_allele, pool$effect_allele),
                          c(top_row$other_allele, pool$other_allele))
  if (is.null(ld0) || !(lead_rsid %in% ld0$rsid)) return(empty)
  eligible <- ld0$rsid[ld0$rsid != lead_rsid & !is.na(ld0$r2) &
                         ld0$r2 >= HEIDI_R2_MIN & ld0$r2 <= HEIDI_R2_MAX]
  if (length(eligible) < HEIDI_MIN_SNP - 1) return(empty)

  elig_d <- pool[pool$rsid %in% eligible, ]
  elig_d <- elig_d[order(-elig_d$log10p_exposure), ]
  keep_rsids <- head(elig_d$rsid, HEIDI_MAX_SNP - 1)
  final_rsids <- c(lead_rsid, keep_rsids)
  final_d <- d[match(final_rsids, d$rsid), ]

  ldF <- get_ld_matrix(final_rsids, final_d$effect_allele, final_d$other_allele)
  if (is.null(ldF) || sum(ldF$rsid == lead_rsid) != 1) return(empty)
  final_d <- final_d[match(ldF$rsid, final_d$rsid), ]
  if (nrow(final_d) < HEIDI_MIN_SNP) return(empty)

  bxy <- bxy_stats(final_d$beta_exposure, final_d$se_exposure, final_d$beta_outcome, final_d$se_outcome)
  top_i <- which(ldF$rsid == lead_rsid)
  other_i <- setdiff(seq_len(nrow(final_d)), top_i)

  d_i <- bxy$bxy[other_i] - bxy$bxy[top_i]
  var_top <- bxy$se_bxy[top_i]^2
  var_i <- bxy$se_bxy[other_i]^2
  r_i_top <- ldF$R[other_i, top_i]
  var_d <- var_i + var_top - 2 * r_i_top * bxy$se_bxy[other_i] * bxy$se_bxy[top_i]
  ok <- is.finite(var_d) & var_d > 0
  if (sum(ok) < HEIDI_MIN_SNP - 1) return(empty)
  d_i <- d_i[ok]; other_i <- other_i[ok]; var_d <- var_d[ok]
  z <- d_i / sqrt(var_d)
  m <- length(z)

  # correlation matrix of the standardized d_i's, for the Davies-method p-value
  Sigma <- diag(m)
  if (m >= 2) {
    for (a in 1:(m - 1)) for (b in (a + 1):m) {
      ia <- other_i[a]; ib <- other_i[b]
      cov_ab <- ldF$R[ia, ib] * bxy$se_bxy[ia] * bxy$se_bxy[ib] -
        ldF$R[ia, top_i] * bxy$se_bxy[ia] * bxy$se_bxy[top_i] -
        ldF$R[ib, top_i] * bxy$se_bxy[ib] * bxy$se_bxy[top_i] +
        var_top
      corr_ab <- cov_ab / sqrt(var_d[a] * var_d[b])
      Sigma[a, b] <- Sigma[b, a] <- max(min(corr_ab, 1), -1)
    }
  }
  T_stat <- sum(z^2)
  eig <- eigen(Sigma, only.values = TRUE, symmetric = TRUE)$values
  eig[eig < 1e-8] <- 0
  pvalue <- tryCatch({
    res <- CompQuadForm::davies(T_stat, eig)
    p <- res$Qq
    if (p <= 0) p <- 1e-300
    if (p > 1) p <- 1
    p
  }, error = function(e) NA_real_)

  plot_data <- data.frame(
    rsid = ldF$rsid,
    r2_with_top = ldF$R[, top_i]^2,
    bxy = bxy$bxy, se_bxy = bxy$se_bxy,
    is_top = ldF$rsid == lead_rsid
  )
  list(pvalue = pvalue, nsnp = nrow(final_d), plot_data = plot_data)
}

plot_heidi <- function(heidi_res, protein_id, symbol) {
  pd <- heidi_res$plot_data
  if (is.null(pd) || nrow(pd) == 0) return(invisible(NULL))
  verdict <- if (is.na(heidi_res$pvalue)) "" else if (heidi_res$pvalue < 0.01) " - FAIL (reject shared variant)" else " - PASS"
  p <- ggplot(pd, aes(x = r2_with_top, y = bxy)) +
    geom_errorbar(aes(ymin = bxy - 1.96 * se_bxy, ymax = bxy + 1.96 * se_bxy), width = 0.02, color = "grey50") +
    geom_point(aes(color = is_top), size = 3) +
    scale_color_manual(values = c(`FALSE` = "black", `TRUE` = "red"), guide = "none") +
    labs(x = expression(LD ~ r^2 ~ "with top SNP"), y = "SMR-style ratio (beta outcome / beta exposure)",
         title = paste0(symbol, " HEIDI test"),
         subtitle = sprintf("p = %s (n=%d SNPs)%s",
                             if (is.na(heidi_res$pvalue)) "NA" else formatC(heidi_res$pvalue, format = "g", digits = 3),
                             heidi_res$nsnp, verdict)) +
    theme_bw()
  ggsave(file.path(PLOTS_DIR, paste0(protein_id, "_heidi_plot.png")), p, width = 6, height = 5, dpi = 300)
}

# --- regional plot ----------------------------------------------------------
# Single-SNP-vs-all LD (PLINK --r2 --ld-snp), not get_ld_matrix()'s full
# pairwise matrix (built for HEIDI's ~20-SNP set - an NxN matrix would be
# needlessly slow for a regional plot's thousands of points). r^2 is
# sign-invariant (unlike the raw signed r HEIDI needs), so no allele
# alignment is required - just merge r2 onto each plotted SNP by rsid.
get_ld_r2_to_lead <- function(rsids, lead_rsid) {
  tmp <- tempfile()
  writeLines(unique(c(lead_rsid, rsids)), paste0(tmp, ".snplist"))
  suppressWarnings(system2(PLINK_BIN,
    c("--bfile", LD_BFILE, "--extract", paste0(tmp, ".snplist"),
      "--memory", "2000", "--threads", "1", "--r2", "--ld-snp", lead_rsid, "--ld-window-kb", "5000",
      "--ld-window", "999999", "--ld-window-r2", "0", "--out", tmp),
    stdout = FALSE, stderr = FALSE))
  ld_path <- paste0(tmp, ".ld")
  on.exit(unlink(paste0(tmp, c(".snplist", ".ld", ".log", ".nosex"))), add = TRUE)
  if (!file.exists(ld_path)) return(NULL)
  ld <- fread(ld_path)
  if (nrow(ld) == 0) return(NULL)
  data.frame(rsid = ld$SNP_B, r2 = ld$R2)
}

LD_COLORS <- c("<0.2" = "#0000CC", "0.2-0.4" = "#87CEEB", "0.4-0.6" = "#00CC00",
                "0.6-0.8" = "#FFA500", ">0.8" = "#FF0000", "no data" = "grey70")
ld_color_bin <- function(r2) {
  bin <- cut(r2, breaks = c(-Inf, 0.2, 0.4, 0.6, 0.8, Inf),
             labels = c("<0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", ">0.8"))
  bin <- as.character(bin)
  bin[is.na(bin)] <- "no data"
  factor(bin, levels = names(LD_COLORS))
}

plot_regional <- function(d, protein_id, symbol, lead_pos, lead_rsid) {
  ld <- tryCatch(get_ld_r2_to_lead(d$rsid, lead_rsid), error = function(e) NULL)
  long <- rbind(
    data.frame(rsid = d$rsid, pos19 = d$pos19, log10p = d$log10p_exposure, track = paste0(symbol, " (pQTL)")),
    data.frame(rsid = d$rsid, pos19 = d$pos19, log10p = d$log10p_outcome, track = paste0(OUTCOME_NAME, " (GWAS)"))
  )
  long$is_sentinel <- long$pos19 == lead_pos
  long <- if (!is.null(ld)) merge(long, ld, by = "rsid", all.x = TRUE) else transform(long, r2 = NA_real_)
  long$ld_bin <- ld_color_bin(long$r2)

  p <- ggplot(long, aes(pos19, log10p)) +
    geom_point(data = subset(long, !is_sentinel), aes(color = ld_bin), alpha = 0.75, size = 1.0) +
    geom_point(data = subset(long, is_sentinel), color = "purple", size = 2.8, shape = 18) +
    scale_color_manual(values = LD_COLORS, name = expression(LD ~ r^2 ~ "to lead"), drop = FALSE) +
    geom_hline(yintercept = GWS_LOG10P, linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = lead_pos, linetype = "dotted", color = "purple") +
    facet_wrap(~track, ncol = 1, scales = "free_y") +
    labs(x = "hg19 position", y = expression(-log[10](p)),
         title = paste0(symbol, " cis region vs ", OUTCOME_NAME)) +
    theme_bw() + theme(legend.position = "bottom")
  ggsave(file.path(PLOTS_DIR, paste0(protein_id, "_regional.png")), p, width = 7, height = 6.5, dpi = 300)
}

coloc_rows <- list()
mr_rows <- list()
heidi_rows <- list()
sensitivity_rows <- list()   # only populated when WINDOW_SIZES is set
featured_rows <- list()      # protein_id -> which window's plots ended up in the report

# PP4 bar used only to decide, in --window-sizes mode, which window(s) are
# "interesting" enough to get full plots - mirrors generate_report_pdf.py's
# default --pp4-threshold so a protein that will show up in the PDF always
# has plots ready for it, regardless of which window revealed it.
PP4_OF_INTEREST <- 0.5

# Computes coloc+HEIDI+MR for one (protein, window radius) pair - the full
# computation (not just numbers) is always done here regardless of whether
# that window ends up plotted, since deciding "is this window interesting"
# requires the coloc/MR result in hand. Plotting/accumulation into
# coloc_rows/mr_rows/heidi_rows (what drives summary_table.csv and the PDF)
# is a separate step (emit_plots) applied to only ONE chosen window per
# protein - see the main loop below.
compute_window <- function(d_full, window_bp, protein_id, symbol) {
  if (!is.na(window_bp)) {
    gs <- d_full$gene_start[1]; ge <- d_full$gene_end[1]
    d <- d_full[d_full$pos38 >= (gs - window_bp) & d_full$pos38 <= (ge + window_bp), ]
  } else {
    d <- d_full
  }
  n_var <- nrow(d)
  win_label <- if (is.na(window_bp)) "default" else sprintf("%dkb", window_bp / 1000)
  win_bp_out <- if (is.na(window_bp)) PRIMARY_WINDOW else window_bp
  if (n_var == 0) {
    cat(sprintf("  window=%s: 0 variants - skipped\n", win_label))
    return(list(window_bp = win_bp_out, n_variants = 0, d = NULL, cres = NULL,
                heidi_res = list(pvalue = NA_real_, nsnp = NA_integer_, plot_data = NULL),
                mrres = NULL, lead_pos = NA_real_, lead_rsid = NA_character_))
  }
  cat(sprintf("  window=%s: %d variants\n", win_label, n_var))

  cres <- tryCatch(run_coloc(d), error = function(e) { message("  coloc failed: ", e$message); NULL })
  lead_pos <- d$pos19[which.max(d$log10p_exposure)]
  lead_rsid <- d$rsid[which.max(d$log10p_exposure)]
  heidi_res <- tryCatch(run_heidi(d, lead_rsid, symbol),
                         error = function(e) { message("  HEIDI failed: ", e$message);
                           list(pvalue = NA_real_, nsnp = NA_integer_, plot_data = NULL) })
  instruments <- clump_instruments(d)
  mrres <- tryCatch(run_mr(d, instruments, protein_id, symbol),
                     error = function(e) { message("  MR failed: ", e$message); NULL })
  if (!is.null(mrres)) mrres$res$hgnc_symbol <- symbol

  list(window_bp = win_bp_out, n_variants = n_var, d = d, cres = cres,
       heidi_res = heidi_res, mrres = mrres, lead_pos = lead_pos, lead_rsid = lead_rsid)
}

# The Wald-ratio/IVW row (whichever applies) from a run_mr() result - the
# "primary" MR estimate used everywhere else in this script for hit-calling
# and table display.
mr_primary_row <- function(mrres) {
  if (is.null(mrres) || is.null(mrres$res) || nrow(mrres$res) == 0) return(NULL)
  cand <- mrres$res[mrres$res$method %in% c("Wald ratio", "Inverse variance weighted"), ]
  if (nrow(cand) == 0) return(NULL)
  cand[1, ]
}

# `list[[i]] <<- value` (complex/subscript assignment via superassignment)
# fails with "object not found" when it appears directly in top-level script
# code (as opposed to inside a function) - an R scoping quirk, not a logic
# bug (plain `<<-` and `<<-` complex-assignment *inside* a function both work
# fine). Every accumulator push below happens inside a function for exactly
# this reason.
push_featured_row <- function(protein_id, symbol, featured) {
  featured_rows[[length(featured_rows) + 1]] <<- data.frame(
    protein_id = protein_id, hgnc_symbol = symbol,
    featured_window_bp = featured$window_bp, is_primary_window = featured$window_bp == PRIMARY_WINDOW)
}

window_qualifies <- function(res, bonf) {
  if (is.null(res$cres) || is.null(res$d)) return(FALSE)
  mrp <- mr_primary_row(res$mrres)
  isTRUE(as.numeric(res$cres$PP.H4.abf) > PP4_OF_INTEREST) ||
    (!is.null(mrp) && isTRUE(mrp$pval < bonf))
}

emit_sensitivity_row <- function(res, protein_id, symbol) {
  mrp <- mr_primary_row(res$mrres)
  sensitivity_rows[[length(sensitivity_rows) + 1]] <<- data.frame(
    protein_id = protein_id, hgnc_symbol = symbol, window_bp = res$window_bp, n_variants = res$n_variants,
    PP.H4.abf = if (!is.null(res$cres)) as.numeric(res$cres$PP.H4.abf) else NA_real_,
    PP.H3.abf = if (!is.null(res$cres)) as.numeric(res$cres$PP.H3.abf) else NA_real_,
    mr_method = if (!is.null(mrp)) ifelse(mrp$method == "Inverse variance weighted", "IVW", "WR") else NA_character_,
    mr_nsnp = if (!is.null(mrp)) mrp$nsnp else NA_integer_,
    mr_beta = if (!is.null(mrp)) mrp$b else NA_real_,
    mr_pval = if (!is.null(mrp)) mrp$pval else NA_real_,
    heidi_pvalue = res$heidi_res$pvalue, heidi_nsnp = res$heidi_res$nsnp
  )
}

# Writes plots + pushes into coloc_rows/mr_rows/heidi_rows for exactly the
# window chosen to represent this protein in the report.
emit_plots <- function(res, protein_id, symbol, safe_id) {
  if (!is.null(res$cres))
    coloc_rows[[length(coloc_rows) + 1]] <<- c(protein_id = protein_id, hgnc_symbol = symbol, res$cres)
  # skip plot generation (LD-coloring PLINK call + ggsave) unless the pQTL
  # itself has a genome-wide-significant SNP here - the numeric coloc/HEIDI
  # results above are still recorded regardless
  has_evidence <- !is.null(res$d) && max(res$d$log10p_exposure, na.rm = TRUE) >= GWS_LOG10P
  if (has_evidence) plot_regional(res$d, safe_id, symbol, res$lead_pos, res$lead_rsid)
  if (has_evidence) plot_heidi(res$heidi_res, safe_id, symbol)
  heidi_rows[[length(heidi_rows) + 1]] <<- data.frame(
    protein_id = protein_id, hgnc_symbol = symbol,
    heidi_pvalue = res$heidi_res$pvalue, heidi_nsnp = res$heidi_res$nsnp)
  if (!is.null(res$mrres)) {
    mr_rows[[length(mr_rows) + 1]] <<- res$mrres$res
    if (nrow(res$mrres$harm) >= 2) {
      p <- mr_scatter_plot(res$mrres$res, res$mrres$harm)[[1]]
      ggsave(file.path(PLOTS_DIR, paste0(safe_id, "_mr_scatter.png")), p, width = 6, height = 5, dpi = 300)
    }
  }
}

if (!is.null(WINDOW_SIZES) && !all(c("gene_start", "gene_end") %in% names(fread(manifest$path[1], nrows = 1))))
  stop("--window-sizes requires gene_start/gene_end columns in the input CSVs - re-run prepare_coloc_mr_inputs.py (updated version) first")

n_prot <- N_TOTAL_PROTEINS  # true total across all shards, not just this shard's row count
bonf <- 0.05 / n_prot

for (i in seq_len(nrow(manifest))) {
  protein_id <- manifest$protein_id[i]
  symbol <- manifest$hgnc_symbol[i]
  safe_id <- gsub("[^A-Za-z0-9]+", "_", protein_id)
  d_full <- fread(manifest$path[i])
  cat(sprintf("[%d/%d] %s (%s): %d variants (max window)\n", i, nrow(manifest), protein_id, symbol, nrow(d_full)))

  if (is.null(WINDOW_SIZES)) {
    res <- compute_window(d_full, NA_real_, protein_id, symbol)
    if (!is.null(res$d)) emit_plots(res, protein_id, symbol, safe_id)
  } else {
    results_by_window <- list()
    for (w in WINDOW_SIZES) {
      res <- compute_window(d_full, w, protein_id, symbol)
      emit_sensitivity_row(res, protein_id, symbol)
      results_by_window[[as.character(w)]] <- res
    }
    # Feature whichever window's plots go in the report: primary if it
    # qualifies (matches single-window behavior exactly), else the narrowest
    # window among the WIDER ones that does - so a protein whose signal only
    # shows up at 500kb/1Mb (not the 150kb default) still gets a full page,
    # per the whole point of doing this sweep, rather than silently vanishing
    # the way it would if only the primary window were ever plotted.
    primary_res <- results_by_window[[as.character(PRIMARY_WINDOW)]]
    featured <- if (window_qualifies(primary_res, bonf)) primary_res else NULL
    if (is.null(featured)) {
      for (w in WINDOW_SIZES) {
        res <- results_by_window[[as.character(w)]]
        if (window_qualifies(res, bonf)) { featured <- res; break }
      }
    }
    if (!is.null(featured)) {
      if (featured$window_bp != PRIMARY_WINDOW)
        cat(sprintf("  -> of interest only at window=%dkb (not primary %dkb) - featuring that window's plots\n",
                    featured$window_bp / 1000, PRIMARY_WINDOW / 1000))
      emit_plots(featured, protein_id, symbol, safe_id)
      push_featured_row(protein_id, symbol, featured)
    }
  }
}

if (!is.null(WINDOW_SIZES)) {
  sensitivity_df <- rbindlist(sensitivity_rows, fill = TRUE)
  fwrite(sensitivity_df, file.path(RESULTS_DIR, "window_sensitivity.csv"))
  cat(sprintf("\nWrote window_sensitivity.csv (%d rows, %d proteins x %d window sizes)\n",
              nrow(sensitivity_df), nrow(manifest), length(WINDOW_SIZES)))
  if (length(featured_rows) > 0) {
    featured_df <- rbindlist(featured_rows, fill = TRUE)
    fwrite(featured_df, file.path(RESULTS_DIR, "featured_windows.csv"))
    n_rescued <- sum(!featured_df$is_primary_window)
    cat(sprintf("Wrote featured_windows.csv (%d proteins get full plots; %d only qualify at a wider-than-primary window)\n",
                nrow(featured_df), n_rescued))
  }
}

coloc_df <- rbindlist(lapply(coloc_rows, as.data.frame), fill = TRUE)
fwrite(coloc_df, file.path(RESULTS_DIR, "coloc_results.csv"))

mr_df <- rbindlist(mr_rows, fill = TRUE)
mr_df$p_bonferroni_threshold <- bonf  # true total across all shards
fwrite(mr_df, file.path(RESULTS_DIR, "mr_results.csv"))

heidi_df <- rbindlist(heidi_rows, fill = TRUE)
fwrite(heidi_df, file.path(RESULTS_DIR, "heidi_results.csv"))

cat("\n=== coloc results ===\n"); print(coloc_df)
cat("\n=== MR results ===\n"); print(mr_df)
cat("\n=== HEIDI results ===\n"); print(heidi_df)

ivw <- mr_df[mr_df$method %in% c("Wald ratio", "Inverse variance weighted"), ]
ivw$method <- ifelse(ivw$method == "Inverse variance weighted", "IVW", "WR")  # short form for display/table width
# A shard can contain no "of interest" protein at all (every window had PP4<=0.5
# and MR p>=Bonferroni) - then coloc_rows/heidi_rows are empty and coloc_df is a
# 0-column data.table, which crashes merge() ("by.x column missing from x").
# In that case skip the merges and write summary_table.csv with a bare header
# (materialized just below) so downstream readers always see the same schema.
# (This used to kill 16/20 shards of a 113-protein run - see
# gscan_cigarettesperday, 2026-09.)
# mr()'s id.exposure/id.outcome swap with DIRECTION (see run_mr(): forward
# puts the protein in id.exposure, reverse puts it in id.outcome instead) -
# coloc_df/heidi_df are always keyed by protein_id regardless of direction, so
# the merge key here must follow DIRECTION or every row silently fails to
# match (found live: a 211-protein reverse run produced a 0-row summary_table
# because every row's id.exposure was the constant outcome trait ID, not the
# protein - the underlying coloc/MR/HEIDI all computed fine).
mr_protein_col <- if (DIRECTION == "forward") "id.exposure" else "id.outcome"
if (is.null(coloc_df) || ncol(coloc_df) == 0) {
  summary_df <- data.table()
} else {
  summary_df <- merge(ivw, coloc_df, by.x = mr_protein_col, by.y = "protein_id")
}
summary_cols <- c("hgnc_symbol.x", "method", "nsnp", "b", "se", "pval",
                   "p_bonferroni_threshold", "PP.H4.abf", "PP.H3.abf",
                   "heidi_pvalue", "heidi_nsnp")
if (ncol(summary_df) > 0) {
  summary_df <- merge(summary_df, heidi_df, by.x = mr_protein_col, by.y = "protein_id", all.x = TRUE)
  if (!is.null(WINDOW_SIZES) && length(featured_rows) > 0) {
    # (featured_windows.csv itself is written in the window-sweep block above)
    summary_df <- merge(summary_df, rbindlist(featured_rows, fill = TRUE)[, .(protein_id, featured_window_bp, is_primary_window)],
                         by.x = mr_protein_col, by.y = "protein_id", all.x = TRUE)
    summary_cols <- c(summary_cols, "featured_window_bp", "is_primary_window")
  }
  summary_df$PP.H4.abf <- as.numeric(summary_df$PP.H4.abf)
  summary_df$PP.H3.abf <- as.numeric(summary_df$PP.H3.abf)
  summary_df <- summary_df[order(summary_df$pval), ]
}
# 0-row frames: fwrite a bare header so downstream readers (merge_coloc_shards.py,
# generate_report_pdf.py) always see a consistent schema. data.table(setNames(
# vector("list", n), cols)) does NOT give n empty named columns - a list of NULLs
# collapses into a single "V1" list-column, so `[, ..cols]` on it still fails
# with "columns not found" (caught by a live test before trusting this fix, not
# just a syntax check - `setNames(data.table(matrix(nrow=0, ncol=n)), cols)` is
# the version that actually produces 0 rows with n distinct named columns).
# id.exposure isn't in summary_cols (it's dropped from the fwrite'd summary
# table) but IS still read off summary_df below (hits_final's filter/print/
# fwrite all reference it), so the empty-fallback needs it too, not just
# summary_cols, or those steps hit the exact same "columns not found" bug.
empty_cols <- union(mr_protein_col, summary_cols)
if (ncol(summary_df) == 0) summary_df <- setNames(data.table(matrix(nrow = 0, ncol = length(empty_cols))), empty_cols)
fwrite(summary_df[, ..summary_cols], file.path(RESULTS_DIR, "summary_table.csv"))

hits_final <- summary_df[summary_df$PP.H4.abf > COLOC_PP4_CUT & summary_df$pval < (0.05 / n_prot), ]
cat(sprintf("\n=== coloc+MR hits (PP4>%.2f AND MR p<Bonferroni) ===\n", COLOC_PP4_CUT))
if (ncol(hits_final) > 0) {
  print(hits_final[, c(mr_protein_col, "hgnc_symbol.x", "PP.H4.abf", "nsnp", "b", "se", "pval", "heidi_pvalue")])
} else {
  cat("(none)\n")
}
fwrite(hits_final, file.path(RESULTS_DIR, "coloc_and_mr_hits.csv"))

cat(sprintf("\nDone. Results + plots in %s\n", RESULTS_DIR))
