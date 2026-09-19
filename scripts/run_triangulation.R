#!/usr/bin/env Rscript
# Three-way triangulation: pQTL (UKB-PPP) x cis-eQTL (GTEx, one tissue) x
# outcome disease GWAS, all on the SAME harmonized variant set (see
# prepare_triangulation_inputs.py). For each protein, tests all three
# pairwise colocalizations + HEIDI tests (pQTL-disease, pQTL-eQTL,
# eQTL-disease) and runs MR twice: pQTL->disease (as in run_coloc_mr.R) and
# eQTL->disease (TWAS-style - does the gene's expression in this tissue
# causally affect the outcome, using GTEx-derived instruments). Produces one
# 3-panel regional plot (pQTL/eQTL/disease, single pos38 axis) per protein.
#
# Self-contained (not sourcing run_coloc_mr.R / run_pqtl_eqtl_coloc.R) for
# the same reason those two are self-contained - the coloc/HEIDI math is a
# copy of the same validated implementation, generalized here via a
# role_dataset()/column-prefix pattern so one function handles all three
# pairs instead of tripling the code.
#
# Usage:
#   env PATH="/opt/homebrew/bin:/opt/homebrew/sbin:/usr/bin:/bin:/usr/sbin:/sbin" \
#     Rscript run_triangulation.R --input-dir db/triangulation_inputs/prostate_cancer_gcst90274714_Prostate \
#       --tissue Prostate --outcome-name "Prostate Cancer" --outcome-id GCST90274714 \
#       --outcome-type cc --outcome-case-fraction 0.16545

suppressMessages({
  library(coloc)
  library(TwoSampleMR)
  library(ieugwasr)
  library(data.table)
  library(ggplot2)
  library(dplyr)
  library(CompQuadForm)
})

parse_args <- function() {
  raw <- commandArgs(trailingOnly = TRUE)
  a <- list(outcome_name = "Outcome", outcome_id = NULL, results_dir = NULL,
            coloc_pp4_cut = 0.8, clump_r2 = 0.001, clump_kb = 1000,
            outcome_type = "quant", outcome_case_fraction = NULL,
            shard_index = "1", shard_count = "1")
  i <- 1
  while (i <= length(raw)) {
    key <- sub("^--", "", raw[i]); key <- gsub("-", "_", key)
    a[[key]] <- raw[i + 1]; i <- i + 2
  }
  if (is.null(a$input_dir)) stop("--input-dir is required (output of prepare_triangulation_inputs.py)")
  if (is.null(a$tissue)) stop("--tissue is required")
  if (is.null(a$outcome_id)) a$outcome_id <- toupper(gsub("[^A-Za-z0-9]+", "_", a$outcome_name))
  if (is.null(a$results_dir)) a$results_dir <- file.path("/Volumes/Elements/protein_PPP/db/results", basename(a$input_dir))
  a$coloc_pp4_cut <- as.numeric(a$coloc_pp4_cut)
  a$clump_r2 <- as.numeric(a$clump_r2); a$clump_kb <- as.numeric(a$clump_kb)
  if (!a$outcome_type %in% c("quant", "cc")) stop("--outcome-type must be 'quant' or 'cc'")
  if (a$outcome_type == "cc" && is.null(a$outcome_case_fraction))
    stop("--outcome-type cc requires --outcome-case-fraction")
  if (!is.null(a$outcome_case_fraction)) a$outcome_case_fraction <- as.numeric(a$outcome_case_fraction)
  a$shard_index <- as.integer(a$shard_index); a$shard_count <- as.integer(a$shard_count)
  if (a$shard_index < 1 || a$shard_index > a$shard_count) stop("--shard-index must be between 1 and --shard-count")
  a
}
args <- parse_args()

INPUT_DIR   <- args$input_dir
RESULTS_DIR <- args$results_dir
PLOTS_DIR   <- file.path(RESULTS_DIR, "plots")
TISSUE      <- args$tissue
OUTCOME_NAME <- args$outcome_name
OUTCOME_ID   <- args$outcome_id
OUTCOME_TYPE <- args$outcome_type
OUTCOME_S    <- args$outcome_case_fraction
GWS_LOG10P  <- -log10(5e-8)
COLOC_PP4_CUT <- args$coloc_pp4_cut
CLUMP_R2 <- args$clump_r2; CLUMP_KB <- args$clump_kb
LD_BFILE  <- "/Volumes/Elements/protein_PPP/ld_reference/EUR"
PLINK_BIN <- genetics.binaRies::get_plink_binary()

HEIDI_R2_MIN <- 0.05; HEIDI_R2_MAX <- 0.90
HEIDI_MAX_SNP <- 20; HEIDI_MIN_SNP <- 3

cat(sprintf("input:  %s\noutput: %s\ntissue: %s\noutcome: %s (%s), type=%s%s\n\n",
            INPUT_DIR, RESULTS_DIR, TISSUE, OUTCOME_NAME, OUTCOME_ID, OUTCOME_TYPE,
            if (OUTCOME_TYPE == "cc") sprintf(" (case fraction=%.4f)", OUTCOME_S) else ""))
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(PLOTS_DIR, showWarnings = FALSE, recursive = TRUE)

manifest <- fread(file.path(INPUT_DIR, "_manifest.csv"))
if (nrow(manifest) == 0) stop("_manifest.csv is empty - nothing to run")

# --shard-index/--shard-count: every protein's analysis is fully independent
# (no shared mutable state), so running N shards as N separate processes in
# parallel is a safe, close-to-linear speedup on a multi-core machine -
# PLINK/R here are effectively single-threaded per protein, so with 28 cores
# available there's substantial idle capacity for this. Interleaved (not
# contiguous) slicing spreads "hard" proteins (big windows, more SNPs) evenly
# across shards rather than letting one shard draw all the slow ones.
N_TOTAL <- nrow(manifest)
SHARD_INDEX <- args$shard_index; SHARD_COUNT <- args$shard_count
if (SHARD_COUNT > 1) {
  manifest <- manifest[seq(SHARD_INDEX, N_TOTAL, by = SHARD_COUNT), ]
  cat(sprintf("Shard %d/%d: %d of %d proteins\n", SHARD_INDEX, SHARD_COUNT, nrow(manifest), N_TOTAL))
}

# --- generic per-role dataset + coloc/HEIDI, reused across all 3 pairs ----
role_dataset <- function(d, role) {
  af_col <- if (role == "eqtl") "maf_eqtl" else paste0("eaf_", role)
  ds <- list(beta = d[[paste0("beta_", role)]], varbeta = d[[paste0("se_", role)]]^2,
             N = d[[paste0("n_", role)]][1], MAF = pmin(d[[af_col]], 1 - d[[af_col]]),
             type = if (role == "outcome") OUTCOME_TYPE else "quant", snp = d$rsid)
  if (role == "outcome" && OUTCOME_TYPE == "cc") ds$s <- OUTCOME_S
  ds
}

run_coloc_pair <- function(d, role1, role2) {
  res <- coloc.abf(dataset1 = role_dataset(d, role1), dataset2 = role_dataset(d, role2))
  as.list(res$summary)
}

bxy_stats <- function(beta1, se1, beta2, se2) {
  bxy <- beta2 / beta1
  var_bxy <- (se2^2 / beta1^2) + (beta2^2 * se1^2 / beta1^4)
  data.frame(bxy = bxy, se_bxy = sqrt(pmax(var_bxy, 0)))
}

get_ld_matrix <- function(rsids, effect_allele, other_allele) {
  tmp <- tempfile()
  writeLines(unique(rsids), paste0(tmp, ".snplist"))
  suppressWarnings(system2(PLINK_BIN,
    c("--bfile", LD_BFILE, "--extract", paste0(tmp, ".snplist"),
      "--r", "square", "--make-just-bim", "--out", tmp),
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

run_heidi_pair <- function(d, lead_rsid, role1, role2) {
  empty <- list(pvalue = NA_real_, nsnp = NA_integer_, plot_data = NULL)
  b1 <- paste0("beta_", role1); s1 <- paste0("se_", role1)
  b2 <- paste0("beta_", role2); s2 <- paste0("se_", role2)
  p1 <- paste0("log10p_", role1)
  top_row <- d[d$rsid == lead_rsid, ][1, ]
  if (is.na(top_row$rsid[1])) return(empty)

  pool <- d[d$rsid != lead_rsid & !is.na(d[[b1]]) & !is.na(d[[b2]]) &
              !is.na(d$effect_allele) & !is.na(d$other_allele), ]
  if (nrow(pool) < HEIDI_MIN_SNP - 1) return(empty)

  all_rsids <- c(lead_rsid, pool$rsid)
  ld0 <- get_ld_matrix(all_rsids, c(top_row$effect_allele, pool$effect_allele),
                        c(top_row$other_allele, pool$other_allele))
  if (is.null(ld0) || !(lead_rsid %in% ld0$rsid)) return(empty)
  top_i0 <- which(ld0$rsid == lead_rsid)
  r2_top <- ld0$R[top_i0, ]^2
  eligible <- ld0$rsid[ld0$rsid != lead_rsid & r2_top >= HEIDI_R2_MIN & r2_top <= HEIDI_R2_MAX]
  if (length(eligible) < HEIDI_MIN_SNP - 1) return(empty)

  elig_d <- pool[pool$rsid %in% eligible, ]
  elig_d <- elig_d[order(-elig_d[[p1]]), ]
  keep_rsids <- head(elig_d$rsid, HEIDI_MAX_SNP - 1)
  final_rsids <- c(lead_rsid, keep_rsids)
  final_d <- d[match(final_rsids, d$rsid), ]

  ldF <- get_ld_matrix(final_rsids, final_d$effect_allele, final_d$other_allele)
  if (is.null(ldF) || sum(ldF$rsid == lead_rsid) != 1) return(empty)
  final_d <- final_d[match(ldF$rsid, final_d$rsid), ]
  if (nrow(final_d) < HEIDI_MIN_SNP) return(empty)

  bxy <- bxy_stats(final_d[[b1]], final_d[[s1]], final_d[[b2]], final_d[[s2]])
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

  plot_data <- data.frame(rsid = ldF$rsid, r2_with_top = ldF$R[, top_i]^2,
                           bxy = bxy$bxy, se_bxy = bxy$se_bxy, is_top = ldF$rsid == lead_rsid)
  list(pvalue = pvalue, nsnp = nrow(final_d), plot_data = plot_data)
}

plot_heidi <- function(heidi_res, protein_id, symbol, label1, label2) {
  pd <- heidi_res$plot_data
  if (is.null(pd) || nrow(pd) == 0) return(invisible(NULL))
  verdict <- if (is.na(heidi_res$pvalue)) "" else if (heidi_res$pvalue < 0.01) " - FAIL" else " - PASS"
  p <- ggplot(pd, aes(x = r2_with_top, y = bxy)) +
    geom_errorbar(aes(ymin = bxy - 1.96 * se_bxy, ymax = bxy + 1.96 * se_bxy), width = 0.02, color = "grey50") +
    geom_point(aes(color = is_top), size = 3) +
    scale_color_manual(values = c(`FALSE` = "black", `TRUE` = "red"), guide = "none") +
    labs(x = expression(LD ~ r^2 ~ "with top SNP"), y = sprintf("SMR-style ratio (%s / %s)", label2, label1),
         title = paste0(symbol, ": ", label1, " vs ", label2, " HEIDI"),
         subtitle = sprintf("p = %s (n=%d SNPs)%s",
                             if (is.na(heidi_res$pvalue)) "NA" else formatC(heidi_res$pvalue, format = "g", digits = 3),
                             heidi_res$nsnp, verdict)) +
    theme_bw()
  ggsave(file.path(PLOTS_DIR, sprintf("%s_heidi_%s_vs_%s.png", protein_id,
                                       gsub("[^A-Za-z0-9]", "", label1), gsub("[^A-Za-z0-9]", "", label2))),
         p, width = 5, height = 4.2, dpi = 300)
}

# --- MR (generic exposure role: "exposure" for pQTL, "eqtl" for eQTL) -----
clump_instruments <- function(d, role) {
  pcol <- paste0("log10p_", role)
  gws <- d[d[[pcol]] >= GWS_LOG10P, ]
  if (nrow(gws) <= 1) return(gws)
  cd <- data.frame(rsid = gws$rsid, pval = 10^(-gws[[pcol]]))
  kept <- tryCatch({
    ieugwasr::ld_clump(cd, clump_kb = CLUMP_KB, clump_r2 = CLUMP_R2, plink_bin = PLINK_BIN, bfile = LD_BFILE)
  }, error = function(e) { message("  ld_clump failed (", e$message, "); keeping single top SNP"); NULL })
  if (is.null(kept)) gws[which.max(gws[[pcol]]), ] else gws[gws$rsid %in% kept$rsid, ]
}

run_mr_generic <- function(d, instruments, protein_id, symbol, role) {
  if (nrow(instruments) == 0) return(NULL)
  b <- paste0("beta_", role); s <- paste0("se_", role); p <- paste0("log10p_", role)
  af <- if (role == "eqtl") "maf_eqtl" else paste0("eaf_", role)
  exp_label <- if (role == "eqtl") paste0(symbol, " (", TISSUE, " eQTL)") else symbol
  exp_dat <- data.frame(
    SNP = instruments$rsid, beta.exposure = instruments[[b]], se.exposure = instruments[[s]],
    effect_allele.exposure = instruments$effect_allele, other_allele.exposure = instruments$other_allele,
    eaf.exposure = instruments[[af]], pval.exposure = 10^(-instruments[[p]]),
    exposure = exp_label, id.exposure = paste0(protein_id, "_", role)
  )
  out_dat <- data.frame(
    SNP = instruments$rsid, beta.outcome = instruments$beta_outcome, se.outcome = instruments$se_outcome,
    effect_allele.outcome = instruments$effect_allele, other_allele.outcome = instruments$other_allele,
    eaf.outcome = instruments$eaf_outcome, pval.outcome = instruments$pval_outcome,
    outcome = OUTCOME_NAME, id.outcome = OUTCOME_ID
  )
  harm <- harmonise_data(exp_dat, out_dat, action = 1)
  methods <- if (nrow(harm) == 1) "mr_wald_ratio"
             else if (nrow(harm) == 2) "mr_ivw"
             else c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
  res <- mr(harm, method_list = methods)
  list(harm = harm, res = res)
}

# --- 3-panel regional plot (single pos38 axis) -----------------------------
# Single-SNP-vs-all LD (PLINK --r2 --ld-snp), not the full pairwise matrix
# get_ld_matrix() computes for HEIDI's ~20-SNP set - a regional plot can have
# thousands of points, where an NxN matrix would be needlessly slow. r^2 is
# sign-invariant (unlike the raw signed r HEIDI needs), so no allele
# alignment is required here - just merge r2 onto each plotted SNP by rsid.
get_ld_r2_to_lead <- function(rsids, lead_rsid) {
  tmp <- tempfile()
  writeLines(unique(c(lead_rsid, rsids)), paste0(tmp, ".snplist"))
  suppressWarnings(system2(PLINK_BIN,
    c("--bfile", LD_BFILE, "--extract", paste0(tmp, ".snplist"),
      "--r2", "--ld-snp", lead_rsid, "--ld-window-kb", "5000",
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
    data.frame(rsid = d$rsid, pos38 = d$pos38, log10p = d$log10p_exposure, track = paste0(symbol, " (pQTL)")),
    data.frame(rsid = d$rsid, pos38 = d$pos38, log10p = d$log10p_eqtl, track = paste0(symbol, " (", TISSUE, " eQTL)")),
    data.frame(rsid = d$rsid, pos38 = d$pos38, log10p = d$log10p_outcome, track = OUTCOME_NAME)
  )
  long$track <- factor(long$track, levels = c(paste0(symbol, " (pQTL)"), paste0(symbol, " (", TISSUE, " eQTL)"), OUTCOME_NAME))
  long$is_sentinel <- long$pos38 == lead_pos
  long <- if (!is.null(ld)) merge(long, ld, by = "rsid", all.x = TRUE) else transform(long, r2 = NA_real_)
  long$ld_bin <- ld_color_bin(long$r2)

  p <- ggplot(long, aes(pos38, log10p)) +
    geom_point(data = subset(long, !is_sentinel), aes(color = ld_bin), alpha = 0.75, size = 1.0) +
    geom_point(data = subset(long, is_sentinel), color = "purple", size = 2.8, shape = 18) +
    scale_color_manual(values = LD_COLORS, name = expression(LD ~ r^2 ~ "to lead"), drop = FALSE) +
    geom_hline(yintercept = GWS_LOG10P, linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = lead_pos, linetype = "dotted", color = "purple") +
    facet_wrap(~track, ncol = 1, scales = "free_y") +
    labs(x = "hg38 position", y = expression(-log[10](p)),
         title = paste0(symbol, ": pQTL vs ", TISSUE, " eQTL vs ", OUTCOME_NAME)) +
    theme_bw() + theme(legend.position = "bottom")
  ggsave(file.path(PLOTS_DIR, paste0(protein_id, "_regional.png")), p, width = 7, height = 8.5, dpi = 300)
}

# --- Z x Z plot (generic pair, same role/label pattern as run_coloc_pair /
# run_heidi_pair) - z = beta * sqrt(2*af*(1-af)) per trait (genotype-SD-
# standardized effect), plotted role1 vs role2. SNPs sharing a causal signal
# fall along a line through the origin; the slope approximates a simple
# (unclumped) MR effect - a coloc.abf-assumption-independent cross-check,
# same logic as scripts/plot_zz.py but native R here so it generalizes to
# all three pairs via role/label args instead of a fixed exposure/outcome pair.
plot_zz_pair <- function(d, protein_id, symbol, role1, role2, label1, label2) {
  geno_sd <- function(af) sqrt(2 * af * (1 - af))
  af_col <- function(role) if (role == "eqtl") "maf_eqtl" else paste0("eaf_", role)
  z1 <- d[[paste0("beta_", role1)]] * geno_sd(d[[af_col(role1)]])
  z2 <- d[[paste0("beta_", role2)]] * geno_sd(d[[af_col(role2)]])
  sig1 <- d[[paste0("log10p_", role1)]] >= GWS_LOG10P
  sig2 <- d[[paste0("log10p_", role2)]] >= GWS_LOG10P
  both <- sig1 & sig2
  cat_ <- factor(ifelse(both, "both GW-sig", ifelse(sig1, paste0(label1, "-sig only"),
                 ifelse(sig2, paste0(label2, "-sig only"), "neither GW-sig"))),
                 levels = c("neither GW-sig", paste0(label1, "-sig only"), paste0(label2, "-sig only"), "both GW-sig"))
  pd <- data.frame(z1 = z1, z2 = z2, cat_ = cat_)
  lvls <- levels(cat_)
  size_vals <- setNames(c(1.0, 1.2, 1.2, 1.8), lvls)
  alpha_vals <- setNames(c(0.35, 0.6, 0.6, 0.9), lvls)
  color_vals <- setNames(c("#999999", "#4C72B0", "#DD8452", "#C44E52"), lvls)
  p <- ggplot(pd, aes(z1, z2)) +
    geom_point(aes(color = cat_, size = cat_, alpha = cat_)) +
    scale_color_manual(values = color_vals, name = NULL) +
    scale_size_manual(values = size_vals, guide = "none") +
    scale_alpha_manual(values = alpha_vals, guide = "none") +
    geom_hline(yintercept = 0, linewidth = 0.3) + geom_vline(xintercept = 0, linewidth = 0.3) +
    labs(x = paste0("z = beta x genotype SD  (", label1, ")"),
         y = paste0("z = beta x genotype SD  (", label2, ")"),
         title = paste0(symbol, ": ", label1, " vs ", label2, " per-SNP standardized effect")) +
    theme_bw() + theme(legend.position = "bottom")
  ggsave(file.path(PLOTS_DIR, sprintf("%s_zz_%s_vs_%s.png", protein_id,
                                       gsub("[^A-Za-z0-9]", "", label1), gsub("[^A-Za-z0-9]", "", label2))),
         p, width = 5.5, height = 5, dpi = 300)
}

rows <- list()

for (i in seq_len(nrow(manifest))) {
  protein_id <- manifest$protein_id[i]
  symbol <- manifest$hgnc_symbol[i]
  safe_id <- gsub("[^A-Za-z0-9]+", "_", protein_id)
  d <- fread(manifest$path[i])
  cat(sprintf("[%d/%d] %s (%s): %d variants\n", i, nrow(manifest), protein_id, symbol, nrow(d)))

  lead_pos <- d$pos38[which.max(d$log10p_exposure)]
  lead_rsid <- d$rsid[which.max(d$log10p_exposure)]

  # Plots (regional's LD-coloring PLINK call + every ggsave) cost real time
  # and are only useful to look at when at least one exposure (pQTL or
  # eQTL) actually has a genome-wide-significant SNP in this window - most
  # of a candidate list's proteins won't, since candidates are selected by
  # DISEASE significance nearby, not by exposure significance. The numeric
  # coloc/HEIDI/MR results are still computed for every protein regardless
  # (that's what the summary CSV needs) - only plot generation is skipped.
  has_evidence <- max(d$log10p_exposure, na.rm = TRUE) >= GWS_LOG10P ||
    max(d$log10p_eqtl, na.rm = TRUE) >= GWS_LOG10P
  if (has_evidence) plot_regional(d, safe_id, symbol, lead_pos, lead_rsid)

  # three pairwise coloc + HEIDI tests
  pairs <- list(c("exposure", "outcome"), c("exposure", "eqtl"), c("eqtl", "outcome"))
  pair_labels <- list(c("pQTL", OUTCOME_NAME), c("pQTL", paste0(TISSUE, " eQTL")), c(paste0(TISSUE, " eQTL"), OUTCOME_NAME))
  row <- list(protein_id = protein_id, hgnc_symbol = symbol, tissue = TISSUE, outcome = OUTCOME_NAME)
  for (k in seq_along(pairs)) {
    r1 <- pairs[[k]][1]; r2 <- pairs[[k]][2]
    tag <- paste0(r1, "_", r2)
    cres <- tryCatch(run_coloc_pair(d, r1, r2), error = function(e) {
      message(sprintf("  coloc(%s,%s) failed: %s", r1, r2, e$message)); NULL })
    row[[paste0("pp4_", tag)]] <- if (!is.null(cres)) as.numeric(cres$PP.H4.abf) else NA_real_
    row[[paste0("pp3_", tag)]] <- if (!is.null(cres)) as.numeric(cres$PP.H3.abf) else NA_real_

    heidi_res <- tryCatch(run_heidi_pair(d, lead_rsid, r1, r2), error = function(e) {
      message(sprintf("  HEIDI(%s,%s) failed: %s", r1, r2, e$message))
      list(pvalue = NA_real_, nsnp = NA_integer_, plot_data = NULL) })
    if (has_evidence) {
      plot_heidi(heidi_res, safe_id, symbol, pair_labels[[k]][1], pair_labels[[k]][2])
      plot_zz_pair(d, safe_id, symbol, r1, r2, pair_labels[[k]][1], pair_labels[[k]][2])
    }
    row[[paste0("heidi_p_", tag)]] <- heidi_res$pvalue
    row[[paste0("heidi_n_", tag)]] <- heidi_res$nsnp
  }

  # two MR arms: pQTL->disease, eQTL->disease (TWAS-style)
  for (role in c("exposure", "eqtl")) {
    instruments <- clump_instruments(d, role)
    mrres <- tryCatch(run_mr_generic(d, instruments, protein_id, symbol, role), error = function(e) {
      message(sprintf("  MR(%s->outcome) failed: %s", role, e$message)); NULL })
    if (!is.null(mrres) && nrow(mrres$res) > 0) {
      prim <- mrres$res[mrres$res$method %in% c("Wald ratio", "Inverse variance weighted"), ]
      if (nrow(prim) > 0) {
        prim <- prim[1, ]
        row[[paste0("mr_method_", role)]] <- ifelse(prim$method == "Inverse variance weighted", "IVW", "WR")
        row[[paste0("mr_nsnp_", role)]] <- prim$nsnp
        row[[paste0("mr_beta_", role)]] <- prim$b
        row[[paste0("mr_pval_", role)]] <- prim$pval
      }
      if (nrow(mrres$harm) >= 2) {
        p <- mr_scatter_plot(mrres$res, mrres$harm)[[1]]
        ggsave(file.path(PLOTS_DIR, paste0(safe_id, "_mr_scatter_", role, ".png")), p, width = 5.5, height = 4.5, dpi = 300)
      }
    } else {
      row[[paste0("mr_method_", role)]] <- NA_character_
      row[[paste0("mr_nsnp_", role)]] <- NA_integer_
      row[[paste0("mr_beta_", role)]] <- NA_real_
      row[[paste0("mr_pval_", role)]] <- NA_real_
    }
  }

  rows[[length(rows) + 1]] <- as.data.frame(row, stringsAsFactors = FALSE)
}

results_df <- rbindlist(rows, fill = TRUE)
results_df$p_bonferroni_threshold <- 0.05 / N_TOTAL  # true total across all shards, not just this shard's count
fwrite(results_df, file.path(RESULTS_DIR, "triangulation_results.csv"))
cat("\n=== triangulation results ===\n"); print(results_df)
cat(sprintf("\nDone. Results + plots in %s\n", RESULTS_DIR))
