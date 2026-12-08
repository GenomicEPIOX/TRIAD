#!/usr/bin/env Rscript
# Fine-mapping step, part 2: statistical fine-mapping of each locus written by prepare_finemap_inputs.py.
#
# Two methods per locus:
#   * SuSiE-RSS (susieR::susie_rss) - allows several independent causal signals; needs an LD matrix,
#     taken from the project's 1000G EUR reference (503 samples, ld_reference/EUR) via PLINK.
#   * Single-causal-variant ABF (coloc::finemap.abf) - no LD needed; assumes exactly ONE causal variant.
#     Kept as a cross-check: where SuSiE finds 2+ signals the ABF credible set is not trustworthy.
# Outputs under --results-dir:
#   pip_table.csv        one row per variant: PIPs, credible-set membership, z, p
#   credible_sets.csv    one row per SuSiE credible set (size, lead variant, purity, genes added later by summarize)
#   locus_summary.csv    one row per locus: variants used, signals found, QC flags
#   plots/<locus>.png    -log10 p coloured by credible set + PIP track
#
# Limits worth knowing (also in docs): LD comes from 503 European 1000G samples, not from the GWAS cohort;
# variants absent from the reference (mostly rare ones and many indels) are dropped, so a causal variant
# that is not in the reference cannot be found; PIPs are conditional on the causal variant being in the data.
suppressMessages({library(data.table); library(susieR); library(coloc)})

parse_args <- function() {
  a <- list(input_dir = NULL, results_dir = NULL, outcome_type = "quant", outcome_case_fraction = NULL,
            coverage = 0.95, max_signals = 10, min_abs_corr = 0.5, maf_min = 0.005, max_variants = 9000,
            min_n_frac = 0.9, max_s = 0.2, min_set_p = 1e-4,
            ld_bfile = "/Volumes/Elements/protein_PPP/ld_reference/EUR", n_eff = NULL,
            shard_index = 1, shard_count = 1)
  argv <- commandArgs(trailingOnly = TRUE); i <- 1
  while (i <= length(argv)) {
    key <- sub("^--", "", argv[i]); key <- gsub("-", "_", key)
    if (!key %in% names(a)) stop("Unknown argument: ", argv[i])
    val <- argv[i + 1]
    a[[key]] <- if (key %in% c("input_dir", "results_dir", "outcome_type", "ld_bfile")) val else as.numeric(val)
    i <- i + 2
  }
  if (is.null(a$input_dir) || is.null(a$results_dir)) stop("--input-dir and --results-dir are required")
  if (a$outcome_type == "cc" && is.null(a$outcome_case_fraction) && is.null(a$n_eff))
    stop("--outcome-type cc requires --outcome-case-fraction (or --n-eff)")
  a
}
args <- parse_args()
PLINK_BIN <- genetics.binaRies::get_plink_binary()
COMP <- c(A = "T", T = "A", C = "G", G = "C")

# Signed LD among rsids, in the reference's own order, with signs flipped to OUR effect allele.
# Variants whose alleles cannot be matched to the reference (different alleles, or strand-flipped) are dropped.
get_ld <- function(rsids, effect_allele, other_allele) {
  tmp <- tempfile(); writeLines(unique(rsids), paste0(tmp, ".snplist"))
  on.exit(unlink(Sys.glob(paste0(tmp, "*"))), add = TRUE)
  suppressWarnings(system2(PLINK_BIN, c("--bfile", args$ld_bfile, "--extract", paste0(tmp, ".snplist"),
    "--r", "square", "--make-just-bim", "--memory", "6000", "--threads", "2", "--out", tmp), stdout = FALSE, stderr = FALSE))
  if (!file.exists(paste0(tmp, ".bim")) || !file.exists(paste0(tmp, ".ld"))) return(NULL)
  bim <- fread(paste0(tmp, ".bim"), header = FALSE, col.names = c("chr", "rsid", "cm", "pos", "a1", "a2"))
  R <- as.matrix(fread(paste0(tmp, ".ld"), header = FALSE))[seq_len(nrow(bim)), seq_len(nrow(bim)), drop = FALSE]
  dup <- duplicated(bim$rsid) | duplicated(bim$rsid, fromLast = TRUE)
  idx <- match(bim$rsid, rsids)
  ea <- effect_allele[idx]; oa <- other_allele[idx]
  sgn <- ifelse(bim$a1 == ea & bim$a2 == oa, 1, ifelse(bim$a1 == oa & bim$a2 == ea, -1, NA))
  keep <- !is.na(sgn) & !dup
  if (sum(keep) < 20) return(NULL)
  R <- R[keep, keep, drop = FALSE] * outer(sgn[keep], sgn[keep])
  R[is.na(R)] <- 0; diag(R) <- 1
  list(rsid = bim$rsid[keep], R = (R + t(R)) / 2, n_ref_matched = sum(!is.na(sgn)), n_allele_mismatch = sum(is.na(sgn)))
}

files <- sort(list.files(args$input_dir, pattern = "\\.csv$", full.names = TRUE))
files <- files[basename(files) != "_manifest.csv" & !startsWith(basename(files), "._")]
files <- files[seq_along(files) %% args$shard_count == (args$shard_index %% args$shard_count)]
dir.create(file.path(args$results_dir, "plots"), recursive = TRUE, showWarnings = FALSE)

pip_all <- list(); cs_all <- list(); sum_all <- list()
for (f in files) {
  locus <- sub("\\.csv$", "", basename(f)); cat(sprintf("[%s] ", locus))
  d <- fread(f); d <- d[!duplicated(rsid) & is.finite(beta) & se > 0 & eaf > 0 & eaf < 1]
  d[, `:=`(effect_allele = toupper(effect_allele), other_allele = toupper(other_allele), maf = pmin(eaf, 1 - eaf))]
  n_input <- nrow(d)
  d <- d[maf >= args$maf_min & nchar(effect_allele) == 1 & nchar(other_allele) == 1]   # SNVs only: reference indel IDs rarely match
  # Variants measured in only part of a meta-analysis (much lower per-variant N) have z-scores that no longer
  # match the reference LD; on the AUD DRD2 locus keeping them gave LD/z inconsistency s=0.50 and nonsense
  # credible sets (single variants with PIP 1 at p=0.0004); dropping them gave s=0.01. Always filter.
  n_ref <- if (all(is.na(d$n))) NA_real_ else quantile(d$n, 0.95, na.rm = TRUE)
  n_low <- if (is.na(n_ref)) 0L else sum(d$n < args$min_n_frac * n_ref, na.rm = TRUE)
  if (!is.na(n_ref)) d <- d[is.na(n) | n >= args$min_n_frac * n_ref]
  pal <- d$effect_allele == COMP[d$other_allele]
  d <- d[!(pal & abs(d$eaf - 0.5) < 0.08)]                                                 # strand-ambiguous palindromes
  base <- list(locus = locus, n_input = n_input, n_after_filters = nrow(d), n_dropped_low_n = n_low)
  if (nrow(d) > args$max_variants) {
    cat("too many variants for a dense LD matrix, skipped\n")
    sum_all[[locus]] <- c(base, status = sprintf("skipped: %d variants > --max-variants", nrow(d))); next
  }
  ld <- if (nrow(d) >= 20) get_ld(d$rsid, d$effect_allele, d$other_allele) else NULL
  if (is.null(ld)) { cat("no LD available\n"); sum_all[[locus]] <- c(base, status = "skipped: no LD for these variants"); next }
  d <- d[match(ld$rsid, rsid)]; R <- ld$R
  z <- d$beta / d$se
  N <- if (!is.null(args$n_eff)) args$n_eff else if (args$outcome_type == "cc")
    4 * median(d$n, na.rm = TRUE) * args$outcome_case_fraction * (1 - args$outcome_case_fraction) else median(d$n, na.rm = TRUE)

  # --- SuSiE-RSS ---
  fit <- tryCatch(suppressWarnings(susie_rss(z = z, R = R, n = N, L = args$max_signals, coverage = args$coverage,
                                              min_abs_corr = args$min_abs_corr, max_iter = 500)), error = function(e) e)
  if (inherits(fit, "error")) { cat("SuSiE failed:", conditionMessage(fit), "\n")
    sum_all[[locus]] <- c(base, status = paste("susie failed:", conditionMessage(fit))); next }
  # allele/LD consistency check: variants whose z disagrees strongly with what their LD neighbours predict
  kr <- tryCatch(kriging_rss(z, R, n = N), error = function(e) NULL)
  n_susp <- if (is.null(kr)) NA_integer_ else sum(kr$conditional_dist$logLR > 2 & abs(kr$conditional_dist$z_std_diff) > 3)
  s_rss <- tryCatch(estimate_s_rss(z, R, n = N), error = function(e) NA_real_)   # 0 = z and LD agree, 1 = they do not
  at_cap <- length(fit$sets$cs) >= args$max_signals
  reliable <- isTRUE(fit$converged) && !is.na(s_rss) && s_rss <= args$max_s && !at_cap
  status <- if (reliable) "ok" else sprintf("UNRELIABLE: %s", paste(c(if (!isTRUE(fit$converged)) "SuSiE did not converge",
              if (at_cap) sprintf("used every allowed signal (L=%d)", args$max_signals),
              if (is.na(s_rss) || s_rss > args$max_s) sprintf("z/LD inconsistency s=%.2f > %.2f", s_rss, args$max_s)), collapse = "; "))

  # --- single-causal-variant ABF ---
  D <- list(snp = d$rsid, beta = d$beta, varbeta = d$se^2, MAF = d$maf, N = N,
            type = if (args$outcome_type == "cc") "cc" else "quant")
  if (D$type == "cc") D$s <- args$outcome_case_fraction
  abf <- tryCatch({ o <- NULL; invisible(capture.output(o <- suppressWarnings(finemap.abf(D)))); o }, error = function(e) NULL)
  # finemap.abf includes a "null" row; renormalise to "one causal variant exists in this region" so the
  # values are comparable with SuSiE PIPs (the ABF posterior for the null is reported separately by coloc).
  if (!is.null(abf)) { abf <- abf[abf$snp != "null", ]; abf$SNP.PP <- abf$SNP.PP / sum(abf$SNP.PP) }
  pip_abf <- if (is.null(abf)) rep(NA_real_, nrow(d)) else abf$SNP.PP[match(d$rsid, abf$snp)]
  if (!is.null(abf)) { po <- order(-pip_abf); abf_cs_size <- which(cumsum(pip_abf[po]) >= args$coverage)[1] } else abf_cs_size <- NA

  cs_id <- rep(0L, nrow(d)); cs <- fit$sets$cs
  if (length(cs)) for (k in seq_along(cs)) cs_id[cs[[k]]] <- ifelse(cs_id[cs[[k]]] == 0L, as.integer(sub("L", "", names(cs)[k])), cs_id[cs[[k]]])
  pip <- as.numeric(fit$pip)
  pt <- data.table(locus = locus, rsid = d$rsid, pos = d$pos, effect_allele = d$effect_allele, other_allele = d$other_allele,
                   eaf = d$eaf, beta = d$beta, se = d$se, z = z, pvalue = d$pvalue,
                   pip_susie = pip, cs = cs_id, pip_abf = pip_abf)
  pip_all[[locus]] <- pt
  if (length(cs)) {
    cs_all[[locus]] <- rbindlist(lapply(seq_along(cs), function(k) {
      ix <- cs[[k]]; top <- ix[which.max(pip[ix])]
      data.table(locus = locus, locus_status = status, cs = as.integer(sub("L", "", names(cs)[k])), size = length(ix),
                 coverage = fit$sets$coverage[k], purity_min_abs_r = fit$sets$purity[k, "min.abs.corr"],
                 lead_rsid = d$rsid[top], lead_pos = d$pos[top], lead_pip = pip[top], lead_p = d$pvalue[top],
                 min_p_in_set = min(d$pvalue[ix]), marginal_support = min(d$pvalue[ix]) < args$min_set_p,
                 span_start = min(d$pos[ix]), span_end = max(d$pos[ix]), cs_pip_sum = sum(pip[ix]),
                 members = paste(d$rsid[ix][order(-pip[ix])][seq_len(min(length(ix), 25))], collapse = ";"))
    }))
  }
  sum_all[[locus]] <- c(base, status = status, n_in_ld_reference = nrow(d), n_allele_mismatch_dropped = ld$n_allele_mismatch,
                        n_eff = round(N), n_signals = length(cs), n_signals_supported = if (length(cs)) sum(sapply(cs, function(ix) min(d$pvalue[ix]) < args$min_set_p)) else 0L, converged = isTRUE(fit$converged), s_rss = round(s_rss, 3),
                        n_suspicious_ld_variants = n_susp, top_pip = max(pip), top_rsid = d$rsid[which.max(pip)],
                        abf_cs95_size = abf_cs_size, min_p = min(d$pvalue))
  cat(sprintf("%d variants, %d signal(s), top PIP %.2f (%s)\n", nrow(d), length(cs), max(pip), d$rsid[which.max(pip)]))

  # --- plot ---
  png(file.path(args$results_dir, "plots", paste0(locus, ".png")), width = 1400, height = 800, res = 130)
  op <- par(mfrow = c(2, 1), mar = c(2, 4.5, 2.5, 1), oma = c(2.5, 0, 0, 0))
  cols <- c("grey70", "#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#999933", "#882255", "#44AA99")
  cc <- cols[pmin(cs_id, 10) + 1]
  plot(d$pos / 1e6, -log10(d$pvalue), pch = 19, cex = 0.5, col = cc, xlab = "", ylab = expression(-log[10](p)),
       main = sprintf("%s: %d variants, %d credible set(s)%s", locus, nrow(d), length(cs), if (reliable) "" else "  - UNRELIABLE, see locus_summary"))
  plot(d$pos / 1e6, pip, pch = 19, cex = ifelse(cs_id > 0, 0.9, 0.4), col = cc, ylim = c(0, 1), ylab = "SuSiE PIP", xlab = "")
  if (length(cs)) text(d$pos[which.max(pip)] / 1e6, max(pip), d$rsid[which.max(pip)], pos = 3, cex = 0.7, xpd = NA)
  mtext(sprintf("Position on chr (hg38, Mb)   |   effective N = %s, LD: 1000G EUR (n=503)", format(round(N), big.mark = ",")),
        side = 1, outer = TRUE, line = 1, cex = 0.8)
  par(op); dev.off()
}

fw <- function(x, name) if (length(x)) fwrite(rbindlist(x, fill = TRUE), file.path(args$results_dir, name))
sfx <- if (args$shard_count > 1) sprintf("_shard%d", args$shard_index) else ""
fw(pip_all, paste0("pip_table", sfx, ".csv")); fw(cs_all, paste0("credible_sets", sfx, ".csv"))
if (length(sum_all)) fwrite(rbindlist(lapply(sum_all, as.list), fill = TRUE), file.path(args$results_dir, paste0("locus_summary", sfx, ".csv")))
cat("Done ->", args$results_dir, "\n")
