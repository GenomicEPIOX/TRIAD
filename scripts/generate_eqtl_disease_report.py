#!/usr/bin/env python3
"""
PDF report for a run_eqtl_disease_coloc.R output: standalone eQTL-vs-disease
results, genome-wide (not limited to the UKB-PPP protein panel). One page
per gene "of interest" - regional plot (LD-colored) + HEIDI + Z x Z + MR
scatter (when available), same visual language as generate_report_pdf.py's
per-protein pages.

Usage:
    python3 scripts/generate_eqtl_disease_report.py \\
      --results-dir db/results/prostate_cancer_gcst90274714_Prostate_eqtl \\
      --tissue Prostate --outcome-label "Prostate Cancer" \\
      --n-candidates-screened 6290 --n-with-eqtl-evidence 815
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def fmt_p(x):
    return "NA" if pd.isna(x) else f"{x:.2e}"


def fmt_f(x):
    return "NA" if pd.isna(x) else f"{x:.3f}"


def add_title_page(pdf, outcome_label, tissue, n_tested, n_interest, n_hits,
                    pp4_threshold, bonferroni, n_candidates_screened, n_with_evidence):
    fig = plt.figure(figsize=(8.5, 11))
    fig.text(0.5, 0.85, outcome_label, fontsize=22, ha="center", weight="bold")
    fig.text(0.5, 0.80, f"Standalone {tissue} eQTL vs disease (no protein/pQTL layer)", fontsize=12, ha="center", color="#555")
    lines = [
        f"Generated genome-wide, not limited to the ~2940-protein UKB-PPP panel.",
        f"Candidate genes found by TSS proximity to a genome-wide-significant",
        f"  disease locus: {n_candidates_screened}",
        f"Of those, with a genome-wide-significant eQTL in their own cis window",
        f"  (fast pre-screen, no PLINK - see screen_eqtl_disease_genes.py): {n_with_evidence}",
        f"Genes actually tested (coloc+HEIDI+MR run): {n_tested}",
        f"Genes of interest (MR p < {bonferroni:.2e} OR coloc PP4 > {pp4_threshold}): {n_interest}",
        f"Strict hits (MR p < {bonferroni:.2e} AND coloc PP4 > 0.8): {n_hits}",
        "",
        "Methodology: identical coloc.abf + HEIDI (Davies method) + MR",
        "(TWAS-style, GTEx-instrumented) as the rest of this pipeline - see",
        "docs/gscan_coloc_mr_pipeline.md - just anchored on GTEx's own gene",
        "TSS positions (tss_distance column) instead of the protein panel's",
        "gene coordinates, so it covers genes with NO measured protein nearby.",
        "",
        "MR is frequently NA here - GTEx's per-tissue N (hundreds) is far",
        "smaller than UKB-PPP's, so many genes have no genome-wide-significant",
        "eQTL instrument to clump even when coloc/HEIDI still run fine.",
    ]
    fig.text(0.08, 0.72, "\n".join(lines), fontsize=9.5, va="top", family="monospace")
    pdf.savefig(fig)
    plt.close(fig)


def add_summary_table(pdf, df: pd.DataFrame, rows_per_page=28):
    cols = ["hgnc_symbol", "method", "nsnp", "b", "pval", "PP.H4.abf", "PP.H3.abf", "heidi_pvalue"]
    headers = ["Gene", "MR", "N", "beta", "MR p", "PP4", "PP3", "HEIDI p"]
    fmt = df[cols].copy()
    fmt["b"] = fmt["b"].map(lambda x: "NA" if pd.isna(x) else f"{x:.3g}")
    fmt["pval"] = fmt["pval"].map(fmt_p)
    fmt["PP.H4.abf"] = fmt["PP.H4.abf"].map(fmt_f)
    fmt["PP.H3.abf"] = fmt["PP.H3.abf"].map(fmt_f)
    fmt["heidi_pvalue"] = fmt["heidi_pvalue"].map(fmt_p)
    fmt["method"] = fmt["method"].fillna("NA")
    fmt["nsnp"] = fmt["nsnp"].map(lambda x: "NA" if pd.isna(x) else str(int(x)))

    for start in range(0, len(fmt), rows_per_page):
        chunk = fmt.iloc[start:start + rows_per_page]
        fig, ax = plt.subplots(figsize=(8.5, 11))
        ax.axis("off")
        if start == 0:
            ax.set_title("All genes tested - sorted by coloc PP4", fontsize=13, pad=20)
        tbl = ax.table(cellText=chunk.values, colLabels=headers, loc="upper center", cellLoc="center")
        tbl.auto_set_font_size(False)
        tbl.set_fontsize(8)
        tbl.scale(1, 1.4)
        pdf.savefig(fig)
        plt.close(fig)


def add_gene_page(pdf, row, plots_dir: Path):
    gene_id, symbol = row["gene_id"], row["hgnc_symbol"]
    safe_id = f"{symbol}_{gene_id}".replace(":", "_")
    import re
    safe_id = re.sub(r"[^A-Za-z0-9]+", "_", f"{symbol}_{gene_id}")

    heidi_str = fmt_p(row.get("heidi_pvalue"))
    method = row.get("method", "NA")
    mr_line = "MR: NA (no genome-wide-significant eQTL instrument)" if pd.isna(method) or method in (None, "NA") else \
        f"MR: {method}, n={int(row['nsnp'])}, beta={row['b']:.3g}, p={fmt_p(row['pval'])}"
    fig = plt.figure(figsize=(8.5, 11))
    header = (f"{symbol}  ({gene_id})\n"
              f"{mr_line}\n"
              f"coloc PP4={fmt_f(row['PP.H4.abf'])}  PP3={fmt_f(row['PP.H3.abf'])}   |   HEIDI p={heidi_str}")
    fig.text(0.5, 0.995, header, fontsize=9.5, ha="center", va="top")

    regional = plots_dir / f"{safe_id}_regional.png"
    if regional.exists():
        ax1 = fig.add_axes([0.08, 0.50, 0.86, 0.44])
        ax1.imshow(plt.imread(regional), interpolation="none")
        ax1.axis("off")

    panels = [plots_dir / f"{safe_id}_mr_scatter.png", plots_dir / f"{safe_id}_zz_plot.png",
              plots_dir / f"{safe_id}_heidi_plot.png"]
    xs = [0.03, 0.36, 0.69]
    for path, x in zip(panels, xs):
        if path.exists():
            ax = fig.add_axes([x, 0.03, 0.30, 0.42])
            ax.imshow(plt.imread(path), interpolation="none")
            ax.axis("off")
    pdf.savefig(fig, dpi=300)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results-dir", required=True)
    ap.add_argument("--tissue", required=True)
    ap.add_argument("--outcome-label", required=True)
    ap.add_argument("--pp4-threshold", type=float, default=0.5)
    ap.add_argument("--n-candidates-screened", type=int, default=0)
    ap.add_argument("--n-with-eqtl-evidence", type=int, default=0)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    results_dir = Path(args.results_dir)
    plots_dir = results_dir / "plots"
    out_path = Path(args.out) if args.out else results_dir / "eqtl_disease_report.pdf"

    df = pd.read_csv(results_dir / "summary_table.csv")
    df["PP.H4.abf"] = pd.to_numeric(df["PP.H4.abf"], errors="coerce")
    df["PP.H3.abf"] = pd.to_numeric(df["PP.H3.abf"], errors="coerce")
    df["pval"] = pd.to_numeric(df["pval"], errors="coerce")
    n_tested = len(df)
    bonf = df["p_bonferroni_threshold"].dropna().iloc[0] if df["p_bonferroni_threshold"].notna().any() else np.nan

    interesting = df[(df["pval"] < bonf) | (df["PP.H4.abf"] > args.pp4_threshold)].sort_values("PP.H4.abf", ascending=False)
    strict_hits = df[(df["pval"] < bonf) & (df["PP.H4.abf"] > 0.8)]
    print(f"{n_tested} genes tested, {len(interesting)} of interest, {len(strict_hits)} strict hits")

    df_sorted = df.sort_values("PP.H4.abf", ascending=False)

    from matplotlib.backends.backend_pdf import PdfPages
    with PdfPages(out_path) as pdf:
        add_title_page(pdf, args.outcome_label, args.tissue, n_tested, len(interesting), len(strict_hits),
                        args.pp4_threshold, bonf, args.n_candidates_screened, args.n_with_eqtl_evidence)
        add_summary_table(pdf, df_sorted)
        for _, row in interesting.iterrows():
            add_gene_page(pdf, row, plots_dir)

    print(f"Report -> {out_path} ({len(interesting)} gene pages)")


if __name__ == "__main__":
    main()
