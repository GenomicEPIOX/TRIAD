#!/usr/bin/env python3
"""
PDF report for a run_triangulation.R output: one combined page per protein
showing the 3-panel regional plot (pQTL / eQTL / disease, single hg38 axis)
plus all three pairwise coloc+HEIDI results (pQTL-disease, pQTL-eQTL,
eQTL-disease) and both MR arms (pQTL->disease, eQTL->disease/TWAS-style) in
one place - built specifically because showing the eQTL comparison and the
disease comparison in separate, differently-shaped outputs made it easy to
mix up e.g. "HEIDI passed" (pQTL-disease) vs "HEIDI failed" (pQTL-eQTL) for
the same protein.

Usage:
    python3 scripts/generate_triangulation_report.py \\
      --results-dir db/results/prostate_cancer_gcst90274714_Prostate \\
      --outcome-label "Prostate Cancer" --tissue Prostate
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


def fmt_p(x):
    return "NA" if pd.isna(x) else f"{x:.2e}"


def fmt_f(x):
    return "NA" if pd.isna(x) else f"{x:.3f}"


def verdict(pp4, heidi_p, pp4_hit=0.8, heidi_alpha=0.01):
    if pd.isna(pp4):
        return "no data"
    if pp4 > pp4_hit and (pd.isna(heidi_p) or heidi_p >= heidi_alpha):
        return "CONCORDANT (shared variant)"
    if pp4 > pp4_hit and heidi_p < heidi_alpha:
        return "coloc high but HEIDI rejects - check manually"
    return "not concordant"


def add_title_page(pdf, outcome_label, tissue, n_tested, bonferroni):
    fig = plt.figure(figsize=(8.5, 11))
    fig.text(0.5, 0.85, f"{outcome_label}", fontsize=22, ha="center", weight="bold")
    fig.text(0.5, 0.80, f"pQTL x {tissue} eQTL x disease triangulation", fontsize=13, ha="center", color="#555")
    lines = [
        f"Proteins tested: {n_tested}",
        f"MR Bonferroni threshold: {bonferroni:.2e}",
        "",
        "Three pairwise coloc.abf + HEIDI tests per protein:",
        "  pQTL vs disease   - does the protein's own cis-pQTL share a causal",
        "                      variant with the disease GWAS signal?",
        f"  pQTL vs {tissue+' eQTL':<14} - is the protein-level effect transcriptionally",
        "                      driven (same variant as the gene's mRNA eQTL)?",
        f"  {tissue+' eQTL':<14} vs disease - does the gene's expression itself (not the",
        "                      protein) share a variant with the disease signal?",
        "",
        "Two MR arms:",
        "  pQTL -> disease   - as in the main report (cis-pQTL instruments)",
        f"  {tissue+' eQTL':<14} -> disease - TWAS-style: does the gene's expression in this",
        "                      tissue causally affect the outcome? Often underpowered",
        "                      (NA) since GTEx's per-tissue N is far smaller than",
        "                      UKB-PPP's - a missing eQTL MR result usually means no",
        "                      genome-wide-significant eQTL instrument existed, not",
        "                      an error.",
        "",
        "Reading the three HEIDI results together is the point of this report:",
        "a protein can show high coloc PP4 for two pairs while HEIDI accepts one",
        "and rejects the other - e.g. a variant driving both pQTL and disease,",
        "with the eQTL signal actually coming from a distinct nearby variant in",
        "the same broad LD block (high PP4, failing HEIDI). See each protein's",
        "page for its own three-way verdicts.",
    ]
    fig.text(0.08, 0.72, "\n".join(lines), fontsize=9.5, va="top", family="monospace")
    pdf.savefig(fig)
    plt.close(fig)


def add_summary_table(pdf, df: pd.DataFrame, rows_per_page=20):
    cols = ["hgnc_symbol", "pp4_exposure_outcome", "heidi_p_exposure_outcome",
            "pp4_exposure_eqtl", "heidi_p_exposure_eqtl",
            "pp4_eqtl_outcome", "heidi_p_eqtl_outcome",
            "mr_pval_exposure", "mr_pval_eqtl"]
    headers = ["Protein", "PP4\npQTL-dis", "HEIDI p\npQTL-dis", "PP4\npQTL-eQTL",
               "HEIDI p\npQTL-eQTL", "PP4\neQTL-dis", "HEIDI p\neQTL-dis",
               "MR p\npQTL->dis", "MR p\neQTL->dis"]
    fmt = df[cols].copy()
    for c in ["pp4_exposure_outcome", "pp4_exposure_eqtl", "pp4_eqtl_outcome"]:
        fmt[c] = fmt[c].map(fmt_f)
    for c in ["heidi_p_exposure_outcome", "heidi_p_exposure_eqtl", "heidi_p_eqtl_outcome",
              "mr_pval_exposure", "mr_pval_eqtl"]:
        fmt[c] = fmt[c].map(fmt_p)

    for start in range(0, len(fmt), rows_per_page):
        chunk = fmt.iloc[start:start + rows_per_page]
        fig, ax = plt.subplots(figsize=(11, 8.5))
        ax.axis("off")
        if start == 0:
            ax.set_title("All proteins tested - three-way summary", fontsize=13, pad=20)
        tbl = ax.table(cellText=chunk.values, colLabels=headers, loc="upper center", cellLoc="center")
        tbl.auto_set_font_size(False)
        tbl.set_fontsize(7.5)
        tbl.scale(1, 1.6)
        pdf.savefig(fig)
        plt.close(fig)


def add_protein_pages(pdf, row, plots_dir: Path, tissue: str, outcome_label: str):
    protein_id, symbol = row["protein_id"], row["hgnc_symbol"]
    from re import sub
    safe_id = sub(r"[^A-Za-z0-9]+", "_", protein_id)

    v_pd = verdict(row["pp4_exposure_outcome"], row["heidi_p_exposure_outcome"])
    v_pe = verdict(row["pp4_exposure_eqtl"], row["heidi_p_exposure_eqtl"])
    v_ed = verdict(row["pp4_eqtl_outcome"], row["heidi_p_eqtl_outcome"])

    # page 1: header + 3-panel regional plot
    fig = plt.figure(figsize=(8.5, 11))
    header = (
        f"{symbol}  ({protein_id})\n"
        f"pQTL-disease: PP4={fmt_f(row['pp4_exposure_outcome'])} HEIDI p={fmt_p(row['heidi_p_exposure_outcome'])} -> {v_pd}\n"
        f"pQTL-{tissue} eQTL: PP4={fmt_f(row['pp4_exposure_eqtl'])} HEIDI p={fmt_p(row['heidi_p_exposure_eqtl'])} -> {v_pe}\n"
        f"{tissue} eQTL-disease: PP4={fmt_f(row['pp4_eqtl_outcome'])} HEIDI p={fmt_p(row['heidi_p_eqtl_outcome'])} -> {v_ed}\n"
        f"MR pQTL->disease: {row.get('mr_method_exposure','NA')}, n={row.get('mr_nsnp_exposure','NA')}, "
        f"beta={row['mr_beta_exposure']:.3g}, p={fmt_p(row['mr_pval_exposure'])}   |   "
        f"MR eQTL->disease: {row.get('mr_method_eqtl','NA')}, "
        f"p={fmt_p(row['mr_pval_eqtl'])}"
    )
    fig.text(0.5, 0.99, header, fontsize=8.5, ha="center", va="top")
    regional = plots_dir / f"{safe_id}_regional.png"
    if regional.exists():
        ax = fig.add_axes([0.08, 0.06, 0.86, 0.83])
        ax.imshow(plt.imread(regional), interpolation="none")
        ax.axis("off")
    pdf.savefig(fig, dpi=300)
    plt.close(fig)

    # page 2: 3 HEIDI plots + 2 MR scatter plots
    fig = plt.figure(figsize=(8.5, 11))
    fig.text(0.5, 0.99, f"{symbol}: HEIDI details and MR scatter plots", fontsize=11, ha="center", va="top")
    heidi_plots = [
        plots_dir / f"{safe_id}_heidi_pQTL_vs_{outcome_label.replace(' ', '')}.png",
        plots_dir / f"{safe_id}_heidi_pQTL_vs_{tissue}eQTL.png",
        plots_dir / f"{safe_id}_heidi_{tissue}eQTL_vs_{outcome_label.replace(' ', '')}.png",
    ]
    for path, x in zip(heidi_plots, [0.02, 0.35, 0.68]):
        if path.exists():
            ax = fig.add_axes([x, 0.55, 0.31, 0.38])
            ax.imshow(plt.imread(path), interpolation="none")
            ax.axis("off")
    mr_plots = [
        plots_dir / f"{safe_id}_mr_scatter_exposure.png",
        plots_dir / f"{safe_id}_mr_scatter_eqtl.png",
    ]
    for path, x in zip(mr_plots, [0.08, 0.52]):
        if path.exists():
            ax = fig.add_axes([x, 0.06, 0.40, 0.42])
            ax.imshow(plt.imread(path), interpolation="none")
            ax.axis("off")
    pdf.savefig(fig, dpi=300)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results-dir", required=True)
    ap.add_argument("--tissue", required=True)
    ap.add_argument("--outcome-label", required=True)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    results_dir = Path(args.results_dir)
    plots_dir = results_dir / "plots"
    out_path = Path(args.out) if args.out else results_dir / "triangulation_report.pdf"

    df = pd.read_csv(results_dir / "triangulation_results.csv")
    bonferroni = df["p_bonferroni_threshold"].iloc[0]
    df = df.sort_values("pp4_exposure_outcome", ascending=False)

    from matplotlib.backends.backend_pdf import PdfPages
    with PdfPages(out_path) as pdf:
        add_title_page(pdf, args.outcome_label, args.tissue, len(df), bonferroni)
        add_summary_table(pdf, df)
        for _, row in df.iterrows():
            add_protein_pages(pdf, row, plots_dir, args.tissue, args.outcome_label)

    print(f"Report -> {out_path} ({len(df)} proteins)")


if __name__ == "__main__":
    main()
