#!/usr/bin/env Rscript
# pQTL vs GTEx eQTL colocalization + HEIDI: for each protein, does its cis
# pQTL signal (UKB-PPP) share a causal variant with its own gene's cis eQTL
# signal in a chosen GTEx tissue? High PP4 + a passing HEIDI test means the
# protein-level association is plausibly transcriptionally driven; a low
# PP4/failing HEIDI means something else is going on - post-transcriptional
# regulation (translation, secretion, protein stability), or (a known Olink
# failure mode) the "pQTL" is really an epitope-binding artifact rather than
# a true abundance change.
#
# This is a v1, deliberately kept simple/self-contained rather than sourcing
# shared code from run_coloc_mr.R (which was mid-run on the prostate cancer
# window sweep when this was written) - the coloc.abf/HEIDI math here is a
# copy of the same validated implementation, adapted for a quant-vs-quant
# comparison with no MR, no direction, no case-control handling (none of
# those apply to a pQTL-eQTL comparison - it's purely "do these two signals
# share one causal variant", the same question coloc/HEIDI always ask).
#
# Inputs:  <input-dir>/<protein>.csv + _manifest.csv, written by
#          scripts/prepare_eqtl_inputs.py
# Outputs: <results-dir>/pqtl_eqtl_coloc_results.csv, heidi_results.csv,
#          summary_table.csv, plots/<protein>_regional.png, *_heidi_plot.png
#
# Usage:
#   env PATH="/opt/homebrew/bin:/opt/homebrew/sbin:/usr/bin:/bin:/usr/sbin:/sbin" \
#     Rscript run_pqtl_eqtl_coloc.R --input-dir db/eqtl_mr_inputs/Prostate --tissue Prostate

suppressMessages({
  library(coloc)
  library(data.table)
  library(ggplot2)
  library(CompQuadForm)
})

parse_args <- function() {
  raw <- commandArgs(trailingOnly = TRUE)
  a <- list(results_dir = NULL, coloc_pp4_cut = 0.8)
  i <- 1
  while (i <= length(raw)) {
    key <- sub("^--", "", raw[i]); key <- gsub("-", "_", key)
    a[[key]] <- raw[i + 1]; i <- i + 2
  }
  if (is.null(a$input_dir)) stop("--input-dir is required (output of prepare_eqtl_inputs.py)")
  if (is.null(a$tissue)) stop("--tissue is required (e.g. Prostate, Whole_Blood)")
  if (is.null(a$results_dir)) a$results_dir <- file.path("/Volumes/Elements/protein_PPP/db/results",
                                                            paste0(basename(a$input_dir), "_vs_pqtl"))
  a$coloc_pp4_cut <- as.numeric(a$coloc_pp4_cut)
  a
}
args <- parse_args()

INPUT_DIR   <- args$input_dir
RESULTS_DIR <- args$results_dir
PLOTS_DIR   <- file.path(RESULTS_DIR, "plots")
TISSUE      <- args$tissue
GWS_LOG10P  <- -log10(5e-8)
COLOC_PP4_CUT <- args$coloc_pp4_cut
LD_BFILE    <- "/Volumes/Elements/protein_PPP/ld_reference/EUR"
PLINK_BIN   <- genetics.binaRies::get_plink_binary()

HEIDI_R2_MIN <- 0.05
HEIDI_R2_MAX <- 0.90
HEIDI_MAX_SNP <- 20
HEIDI_MIN_SNP <- 3

cat(sprintf("input:  %s\noutput: %s\ntissue: %s\n\n", INPUT_DIR, RESULTS_DIR, TISSUE))
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(PLOTS_DIR, showWarnings = FALSE, recursive = TRUE)

manifest <- fread(file.path(INPUT_DIR, "_manifest.csv"))
if (nrow(manifest) == 0) stop("_manifest.csv is empty - nothing to run")

# --- coloc (both sides quant - pQTL NPX level, eQTL expression level) -----
run_coloc <- function(d) {
  d1 <- list(beta = d$beta_exposure, varbeta = d$se_exposure^2, N = d$n_exposure[1],
             MAF = pmin(d$eaf_exposure, 1 - d$eaf_exposure), type = "quant", snp = d$rsid)
  d2 <- list(beta = d$beta_eqtl, varbeta = d$se_eqtl^2, N = d$n_eqtl[1],
             MAF = pmin(d$maf_eqtl, 1 - d$maf_eqtl), type = "quant", snp = d$rsid)
  res <- coloc.abf(dataset1 = d1, dataset2 = d2)
  as.list(res$summary)
}

# --- HEIDI (identical math to run_coloc_mr.R's, "outcome" = eQTL here) ----
bxy_stats <- function(beta_exp, se_exp, beta_out, se_out) {
  bxy <- beta_out / beta_exp
  var_bxy <- (se_out^2 / beta_exp^2) + (beta_out^2 * se_exp^2 / beta_exp^4)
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

run_heidi <- function(d, lead_rsid) {
  empty <- list(pvalue = NA_real_, nsnp = NA_integer_, plot_data = NULL)
  top_row <- d[d$rsid == lead_rsid, ][1, ]
  if (is.na(top_row$rsid[1])) return(empty)

  pool <- d[d$rsid != lead_rsid & !is.na(d$beta_exposure) & !is.na(d$beta_eqtl) &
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
  elig_d <- elig_d[order(-elig_d$log10p_exposure), ]
  keep_rsids <- head(elig_d$rsid, HEIDI_MAX_SNP - 1)
  final_rsids <- c(lead_rsid, keep_rsids)
  final_d <- d[match(final_rsids, d$rsid), ]

  ldF <- get_ld_matrix(final_rsids, final_d$effect_allele, final_d$other_allele)
  if (is.null(ldF) || sum(ldF$rsid == lead_rsid) != 1) return(empty)
  final_d <- final_d[match(ldF$rsid, final_d$rsid), ]
  if (nrow(final_d) < HEIDI_MIN_SNP) return(empty)

  bxy <- bxy_stats(final_d$beta_exposure, final_d$se_exposure, final_d$beta_eqtl, final_d$se_eqtl)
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

plot_heidi <- function(heidi_res, protein_id, symbol) {
  pd <- heidi_res$plot_data
  if (is.null(pd) || nrow(pd) == 0) return(invisible(NULL))
  verdict <- if (is.na(heidi_res$pvalue)) "" else if (heidi_res$pvalue < 0.01) " - FAIL (reject shared variant)" else " - PASS"
  p <- ggplot(pd, aes(x = r2_with_top, y = bxy)) +
    geom_errorbar(aes(ymin = bxy - 1.96 * se_bxy, ymax = bxy + 1.96 * se_bxy), width = 0.02, color = "grey50") +
    geom_point(aes(color = is_top), size = 3) +
    scale_color_manual(values = c(`FALSE` = "black", `TRUE` = "red"), guide = "none") +
    labs(x = expression(LD ~ r^2 ~ "with top SNP"), y = "SMR-style ratio (beta eQTL / beta pQTL)",
         title = paste0(symbol, " pQTL vs ", TISSUE, " eQTL HEIDI test"),
         subtitle = sprintf("p = %s (n=%d SNPs)%s",
                             if (is.na(heidi_res$pvalue)) "NA" else formatC(heidi_res$pvalue, format = "g", digits = 3),
                             heidi_res$nsnp, verdict)) +
    theme_bw()
  ggsave(file.path(PLOTS_DIR, paste0(protein_id, "_heidi_plot.png")), p, width = 6, height = 5, dpi = 300)
}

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
    data.frame(rsid = d$rsid, pos38 = d$pos38, log10p = d$log10p_eqtl, track = paste0(symbol, " (", TISSUE, " eQTL)"))
  )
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
         title = paste0(symbol, " cis region: pQTL vs ", TISSUE, " eQTL")) +
    theme_bw() + theme(legend.position = "bottom")
  ggsave(file.path(PLOTS_DIR, paste0(protein_id, "_regional.png")), p, width = 7, height = 6.5, dpi = 300)
}

coloc_rows <- list()
heidi_rows <- list()

for (i in seq_len(nrow(manifest))) {
  protein_id <- manifest$protein_id[i]
  symbol <- manifest$hgnc_symbol[i]
  safe_id <- gsub("[^A-Za-z0-9]+", "_", protein_id)
  d <- fread(manifest$path[i])
  cat(sprintf("[%d/%d] %s (%s): %d variants\n", i, nrow(manifest), protein_id, symbol, nrow(d)))

  cres <- tryCatch(run_coloc(d), error = function(e) { message("  coloc failed: ", e$message); NULL })
  if (!is.null(cres))
    coloc_rows[[length(coloc_rows) + 1]] <- c(protein_id = protein_id, hgnc_symbol = symbol, tissue = TISSUE, cres)

  lead_pos <- d$pos38[which.max(d$log10p_exposure)]
  lead_rsid <- d$rsid[which.max(d$log10p_exposure)]
  # skip plot generation (LD-coloring PLINK call + ggsave) unless at least
  # one exposure (pQTL or eQTL) has a genome-wide-significant SNP here -
  # numeric coloc/HEIDI results are still computed for every protein either way
  has_evidence <- max(d$log10p_exposure, na.rm = TRUE) >= GWS_LOG10P ||
    max(d$log10p_eqtl, na.rm = TRUE) >= GWS_LOG10P
  if (has_evidence) plot_regional(d, safe_id, symbol, lead_pos, lead_rsid)

  heidi_res <- tryCatch(run_heidi(d, lead_rsid),
                         error = function(e) { message("  HEIDI failed: ", e$message);
                           list(pvalue = NA_real_, nsnp = NA_integer_, plot_data = NULL) })
  if (has_evidence) plot_heidi(heidi_res, safe_id, symbol)
  heidi_rows[[length(heidi_rows) + 1]] <- data.frame(
    protein_id = protein_id, hgnc_symbol = symbol, tissue = TISSUE,
    heidi_pvalue = heidi_res$pvalue, heidi_nsnp = heidi_res$nsnp)
}

coloc_df <- rbindlist(lapply(coloc_rows, as.data.frame), fill = TRUE)
fwrite(coloc_df, file.path(RESULTS_DIR, "pqtl_eqtl_coloc_results.csv"))

heidi_df <- rbindlist(heidi_rows, fill = TRUE)
fwrite(heidi_df, file.path(RESULTS_DIR, "heidi_results.csv"))

cat("\n=== pQTL vs eQTL coloc results ===\n"); print(coloc_df)
cat("\n=== HEIDI results ===\n"); print(heidi_df)

summary_df <- merge(coloc_df, heidi_df, by = c("protein_id", "hgnc_symbol", "tissue"))
summary_df$PP.H4.abf <- as.numeric(summary_df$PP.H4.abf)
summary_df$PP.H3.abf <- as.numeric(summary_df$PP.H3.abf)
summary_df <- summary_df[order(-PP.H4.abf)]
fwrite(summary_df[, .(hgnc_symbol, protein_id, tissue, PP.H4.abf, PP.H3.abf, heidi_pvalue, heidi_nsnp)],
       file.path(RESULTS_DIR, "summary_table.csv"))

concordant <- summary_df[PP.H4.abf > COLOC_PP4_CUT]
cat(sprintf("\n=== transcriptionally concordant (PP4 > %.2f) ===\n", COLOC_PP4_CUT))
print(concordant[, .(hgnc_symbol, protein_id, PP.H4.abf, heidi_pvalue)])

cat(sprintf("\nDone. Results + plots in %s\n", RESULTS_DIR))
