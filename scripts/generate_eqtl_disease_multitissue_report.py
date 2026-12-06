#!/usr/bin/env python3
"""
Combined report for the standalone eQTL-vs-disease pipeline run across
MULTIPLE GTEx tissues: one page per gene "of interest" in ANY tissue,
showing its single best-PP4 tissue's plots plus a compact table of every
tissue it was tested in. Unlike generate_multitissue_report.py (which
starts from a fixed, tissue-independent protein list, so "no evidence in
any tissue" is a clean, meaningful category), a standalone eQTL gene's
candidate status is tissue-specific from the start (find_eqtl_overlaps.py
runs separately per tissue, and GTEx doesn't test every gene in every
tissue), so there's no single shared "not found anywhere" gene list to
report here - only genes actually screened as candidates in at least one
tissue.

Usage:
    python3 scripts/generate_eqtl_disease_multitissue_report.py \\
      --results-root db/results/gscan_drinksperweek_eqtl_bytissue \\
      --tissues Whole_Blood,Liver,... --outcome-label "Drinks Per Week" \\
      --out db/results/gscan_drinksperweek_eqtl_bytissue/eqtl_disease_multitissue_report.pdf
"""
import argparse
import re
import textwrap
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


def safe_name(gene_id: str, symbol: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", f"{symbol}_{gene_id}")


def add_title_page(pdf, outcome_label, tissues, n_rows, n_genes, n_interest, n_hits, pp4_threshold):
    n_tissues = len(tissues)
    fig = plt.figure(figsize=(8.5, 11))
    fig.text(0.5, 0.85, outcome_label, fontsize=22, ha="center", weight="bold")
    fig.text(0.5, 0.80, f"Standalone eQTL vs disease, {n_tissues} GTEx tissue(s) (no protein/pQTL layer)", fontsize=11, ha="center", color="#555")
    lines = [
        f"Total (gene, tissue) results across {n_tissues} tissue(s): {n_rows}",
        f"Distinct genes tested in at least one tissue: {n_genes}",
        f"Genes of interest in >=1 tissue (MR p<Bonferroni OR PP4>{pp4_threshold}): {n_interest}",
        f"Strict hits in >=1 tissue (PP4>0.8 AND MR p<Bonferroni): {n_hits}",
        "",
        "Each gene below is shown once, using its single highest-PP4 tissue's",
        "plots - the summary table lists every tissue it was actually tested",
        "in (find_eqtl_overlaps.py + screen_eqtl_disease_genes.py run",
        "independently per tissue, so a gene's candidacy and its Bonferroni",
        "denominator are both tissue-specific, unlike the protein-anchored",
        "pipeline's single shared candidate list).",
    ]
    fig.text(0.08, 0.72, "\n".join(lines), fontsize=9.5, va="top", family="monospace")
    tissue_text = textwrap.fill("Tissues: " + ", ".join(tissues), width=95,
                                break_on_hyphens=False, break_long_words=False)
    fig.text(0.08, 0.35, tissue_text, fontsize=8, va="top", family="monospace", color="#555")
    pdf.savefig(fig)
    plt.close(fig)


def add_summary_table(pdf, best_rows: pd.DataFrame, rows_per_page=26):
    cols = ["hgnc_symbol", "tissue", "n_tissues_tested", "method", "PP.H4.abf", "PP.H3.abf", "heidi_pvalue", "pval"]
    headers = ["Gene", "Best tissue", "N tissues", "MR", "PP4", "PP3", "HEIDI p", "MR p"]
    fmt = best_rows[cols].copy()
    fmt["PP.H4.abf"] = fmt["PP.H4.abf"].map(fmt_f)
    fmt["PP.H3.abf"] = fmt["PP.H3.abf"].map(fmt_f)
    fmt["heidi_pvalue"] = fmt["heidi_pvalue"].map(fmt_p)
    fmt["pval"] = fmt["pval"].map(fmt_p)
    fmt["method"] = fmt["method"].fillna("NA")

    for start in range(0, len(fmt), rows_per_page):
        chunk = fmt.iloc[start:start + rows_per_page]
        fig, ax = plt.subplots(figsize=(11, 8.5))
        ax.axis("off")
        if start == 0:
            ax.set_title("Genes of interest - best tissue per gene, sorted by PP4", fontsize=13, pad=20)
        tbl = ax.table(cellText=chunk.values, colLabels=headers, loc="upper center", cellLoc="center")
        tbl.auto_set_font_size(False)
        tbl.set_fontsize(7.5)
        tbl.scale(1, 1.5)
        pdf.savefig(fig)
        plt.close(fig)


def add_gene_page(pdf, best_row, all_rows_for_gene: pd.DataFrame, results_root: Path):
    gene_id, symbol, tissue = best_row["gene_id"], best_row["hgnc_symbol"], best_row["tissue"]
    safe_id = safe_name(gene_id, symbol)
    plots_dir = results_root / tissue / "plots"

    method = best_row.get("method")
    mr_line = "MR: NA" if pd.isna(method) or method in (None, "NA") else \
        f"MR: {method}, n={int(best_row['nsnp'])}, beta={best_row['b']:.3g}, p={fmt_p(best_row['pval'])}"
    fig = plt.figure(figsize=(8.5, 11))
    header = (f"{symbol}  ({gene_id})  -  best tissue: {tissue} "
              f"({len(all_rows_for_gene)} of tested tissues had evidence)\n"
              f"{mr_line}   |   coloc PP4={fmt_f(best_row['PP.H4.abf'])}  PP3={fmt_f(best_row['PP.H3.abf'])}"
              f"   |   HEIDI p={fmt_p(best_row['heidi_pvalue'])}")
    fig.text(0.5, 0.995, header, fontsize=9, ha="center", va="top")

    other = all_rows_for_gene.sort_values("PP.H4.abf", ascending=False)
    lines = ["All tissues this gene was tested in:"]
    for _, r in other.iterrows():
        lines.append(f"  {r['tissue']:<38} PP4={fmt_f(r['PP.H4.abf']):<8} HEIDI={fmt_p(r['heidi_pvalue']):<10} MR p={fmt_p(r['pval'])}")
    fig.text(0.06, 0.955, "\n".join(lines), fontsize=6.8, va="top", family="monospace")

    regional = plots_dir / f"{safe_id}_regional.png"
    if regional.exists():
        ax1 = fig.add_axes([0.08, 0.48, 0.86, 0.42])
        ax1.imshow(plt.imread(regional), interpolation="none")
        ax1.axis("off")

    panels = [plots_dir / f"{safe_id}_mr_scatter.png", plots_dir / f"{safe_id}_zz_plot.png",
              plots_dir / f"{safe_id}_heidi_plot.png"]
    xs = [0.03, 0.36, 0.69]
    for path, x in zip(panels, xs):
        if path.exists():
            ax = fig.add_axes([x, 0.02, 0.30, 0.40])
            ax.imshow(plt.imread(path), interpolation="none")
            ax.axis("off")
    pdf.savefig(fig, dpi=300)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results-root", required=True, help="dir containing one subdir per tissue, each a run_eqtl_disease_coloc.R results-dir")
    ap.add_argument("--tissues", required=True, help="comma-separated tissue names (subdirs of --results-root)")
    ap.add_argument("--outcome-label", required=True)
    ap.add_argument("--pp4-threshold", type=float, default=0.5)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    results_root = Path(args.results_root)
    tissues = args.tissues.split(",")

    frames = []
    for t in tissues:
        p = results_root / t / "summary_table.csv"
        if not p.exists():
            print(f"WARNING: no summary_table.csv for tissue {t} at {p} - skipping")
            continue
        df = pd.read_csv(p)
        if len(df) == 0:
            continue
        df["PP.H4.abf"] = pd.to_numeric(df["PP.H4.abf"], errors="coerce")
        df["PP.H3.abf"] = pd.to_numeric(df["PP.H3.abf"], errors="coerce")
        df["pval"] = pd.to_numeric(df["pval"], errors="coerce")
        frames.append(df)
    if not frames:
        raise SystemExit("No non-empty summary_table.csv found in any tissue - nothing to report")
    combined = pd.concat(frames, ignore_index=True)
    combined.to_csv(results_root / "all_tissues_combined.csv", index=False)

    n_genes = combined["gene_id"].nunique()
    bonf = combined["p_bonferroni_threshold"].dropna().iloc[0] if combined["p_bonferroni_threshold"].notna().any() else np.nan
    interesting = combined[(combined["pval"] < bonf) | (combined["PP.H4.abf"] > args.pp4_threshold)]
    strict = combined[(combined["pval"] < bonf) & (combined["PP.H4.abf"] > 0.8)]
    print(f"{len(combined)} (gene,tissue) rows, {n_genes} distinct genes, "
          f"{interesting['gene_id'].nunique()} genes of interest, {strict['gene_id'].nunique()} strict hits")

    n_tested_map = combined.groupby("gene_id").size()
    best_rows = interesting.loc[interesting.groupby("gene_id")["PP.H4.abf"].idxmax()].copy()
    best_rows["n_tissues_tested"] = best_rows["gene_id"].map(n_tested_map)
    best_rows = best_rows.sort_values("PP.H4.abf", ascending=False)

    from matplotlib.backends.backend_pdf import PdfPages
    with PdfPages(args.out) as pdf:
        add_title_page(pdf, args.outcome_label, tissues, len(combined), n_genes,
                        len(best_rows), best_rows["gene_id"].isin(strict["gene_id"]).sum(), args.pp4_threshold)
        add_summary_table(pdf, best_rows)
        for _, best_row in best_rows.iterrows():
            all_for_gene = combined[combined["gene_id"] == best_row["gene_id"]]
            add_gene_page(pdf, best_row, all_for_gene, results_root)

    print(f"Report -> {args.out} ({len(best_rows)} gene pages)")


if __name__ == "__main__":
    main()
