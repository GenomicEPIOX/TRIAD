#!/usr/bin/env python3
"""
Assemble a single PDF report from a completed coloc+MR run: a title/methods
page, a summary table of every protein tested, and one page per "protein of
interest" (regional plot + MR scatter + Z x Z plot, with its stats).

"Protein of interest" = MR p-value below the Bonferroni threshold used by
run_coloc_mr.R, OR coloc PP.H4 above --pp4-threshold (default 0.5 - looser
than the strict 0.8 hit bar, so near-misses like APOBR in the GSCAN pilot
still get a page; see docs/gscan_coloc_mr_pipeline.md for why PP4 alone can
under-call a real signal). Adjust with --pp4-threshold / --mr-alpha if a
future trait needs a different cut.

Usage:
    python3 scripts/generate_report_pdf.py --trait-view gscan_drinksperweek \\
      --outcome-label DrinksPerWeek

Expects run_coloc_mr.R to have already produced
db/results/<trait-view>/{coloc_results.csv,mr_results.csv} and
db/coloc_mr_inputs/<trait-view>/<protein>.csv (for the Z x Z plot, generated
here on demand for proteins of interest that don't already have one).
"""
import argparse
import os
import gc
import re
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(os.environ.get("PIPELINE_ROOT", "/Volumes/Elements/protein_PPP"))


def safe_name(protein_id: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", protein_id)


MR_METHOD_SHORT = {"Inverse variance weighted": "IVW", "Wald ratio": "WR"}


def load_combined(results_dir: Path) -> pd.DataFrame:
    coloc = pd.read_csv(results_dir / "coloc_results.csv")
    mr = pd.read_csv(results_dir / "mr_results.csv")
    primary = mr[mr["method"].isin(["Wald ratio", "Inverse variance weighted"])].copy()
    primary = primary.rename(columns={"id.exposure": "protein_id"})
    primary["method"] = primary["method"].map(MR_METHOD_SHORT)
    # both frames carry hgnc_symbol independently; drop coloc's copy before
    # merging on protein_id so the result has one unambiguous protein_id /
    # hgnc_symbol column each, not a duplicate-named or _x/_y-suffixed pair
    coloc_small = coloc.drop(columns=["hgnc_symbol"])
    combined = primary.merge(coloc_small, on="protein_id")
    heidi_path = results_dir / "heidi_results.csv"
    if heidi_path.exists():
        heidi = pd.read_csv(heidi_path)[["protein_id", "heidi_pvalue", "heidi_nsnp"]]
        combined = combined.merge(heidi, on="protein_id", how="left")
    else:
        combined["heidi_pvalue"] = np.nan
        combined["heidi_nsnp"] = np.nan
    combined["PP.H4.abf"] = combined["PP.H4.abf"].astype(float)
    combined["PP.H3.abf"] = combined["PP.H3.abf"].astype(float)
    featured_path = results_dir / "featured_windows.csv"
    if featured_path.exists():
        featured = pd.read_csv(featured_path)[["protein_id", "featured_window_bp", "is_primary_window"]]
        combined = combined.merge(featured, on="protein_id", how="left")
    return combined.sort_values("pval")


def load_sensitivity(results_dir: Path) -> pd.DataFrame | None:
    """window_sensitivity.csv, if run_coloc_mr.R was run with --window-sizes:
    one row per (protein, window radius tested), independent of which window
    (if any) ended up "featured" with full plots in the main report - see
    add_protein_page for how this is rendered per protein."""
    path = results_dir / "window_sensitivity.csv"
    return pd.read_csv(path) if path.exists() else None


def ensure_zz_plot(protein_id: str, symbol: str, outcome_label: str,
                    input_dir: Path, plots_dir: Path) -> Path | None:
    out_path = plots_dir / f"{safe_name(protein_id)}_zz_plot.png"
    if out_path.exists():
        return out_path
    csv_path = input_dir / f"{safe_name(protein_id)}.csv"
    if not csv_path.exists():
        return None
    subprocess.run([sys.executable, str(ROOT / "scripts" / "plot_zz.py"), str(csv_path),
                     "--protein-label", symbol, "--outcome-label", outcome_label,
                     "--out", str(out_path)], check=True, capture_output=True)
    return out_path if out_path.exists() else None


def add_title_page(pdf, trait_view, outcome_label, n_tested, n_interest, n_hits,
                    pp4_threshold, bonferroni, sensitivity=None, n_rescued=0):
    fig = plt.figure(figsize=(8.5, 11))
    fig.text(0.5, 0.85, f"{outcome_label}", fontsize=24, ha="center", weight="bold")
    fig.text(0.5, 0.80, "UKB-PPP pQTL coloc + MR report", fontsize=14, ha="center", color="#555")
    lines = [
        f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M')}",
        f"Trait view: {trait_view}",
        f"Proteins tested: {n_tested}",
        f"Proteins of interest (MR p < {bonferroni:.2e} OR coloc PP4 > {pp4_threshold}): {n_interest}",
        f"Strict hits (MR p < {bonferroni:.2e} AND coloc PP4 > 0.8): {n_hits}",
    ]
    if sensitivity is not None:
        windows = sorted(sensitivity["window_bp"].unique())
        wlabel = "/".join(f"{int(w)//1000}kb" for w in windows)
        lines.append(f"Window sensitivity sweep: tested at {wlabel} for every protein; "
                     f"{n_rescued} protein(s) below are shown using a wider-than-default "
                     f"window because they only qualify as 'of interest' there")
    lines += [
        "",
        "Methodology:",
        "- coloc.abf: cis window (protein gene body +/-150kb default), type=quant both traits",
        "- MR instruments: genome-wide-significant (p<=5e-8) cis pQTLs,",
        "  LD-clumped (r2<0.001, 1Mb) against 1000G EUR",
        "- MR: Wald ratio (WR, 1 instrument) or IVW/MR-Egger/weighted median (>=2)",
        "- HEIDI: tests whether the pQTL's top SNP and the outcome signal share one",
        "  causal variant, using LD-neighboring SNPs (r2 0.05-0.9 with the top SNP,",
        "  up to 20) rather than the coloc/window approach - p<0.01 means reject",
        "  (drifting SMR-style ratios = likely two distinct variants, not one shared)",
        "- 'Of interest' is intentionally looser than the strict PP4>0.8 AND",
        "  Bonferroni-MR hit bar - coloc.abf can under-call PP4 in windows with more",
        "  than one signal (see docs/gscan_coloc_mr_pipeline.md); a near-miss here",
        "  may still be real - check its HEIDI result too.",
    ]
    fig.text(0.1, 0.65, "\n".join(lines), fontsize=10, va="top", family="monospace")
    pdf.savefig(fig)
    plt.close(fig)


def add_summary_table(pdf, df: pd.DataFrame, rows_per_page=28):
    cols = ["hgnc_symbol", "method", "nsnp", "b", "pval", "PP.H4.abf", "PP.H3.abf", "heidi_pvalue"]
    headers = ["Protein", "MR", "N", "beta", "MR p", "PP4", "PP3", "HEIDI p"]
    fmt = df[cols].copy()
    fmt["b"] = fmt["b"].map(lambda x: f"{x:.3g}")
    fmt["pval"] = fmt["pval"].map(lambda x: f"{x:.2e}")
    fmt["PP.H4.abf"] = fmt["PP.H4.abf"].map(lambda x: f"{x:.3f}")
    fmt["PP.H3.abf"] = fmt["PP.H3.abf"].map(lambda x: f"{x:.3f}")
    fmt["heidi_pvalue"] = fmt["heidi_pvalue"].map(lambda x: "NA" if pd.isna(x) else f"{x:.2e}")

    for start in range(0, len(fmt), rows_per_page):
        chunk = fmt.iloc[start:start + rows_per_page]
        fig, ax = plt.subplots(figsize=(8.5, 11))
        ax.axis("off")
        if start == 0:
            ax.set_title("Protein results (sorted by MR p-value)", fontsize=13, pad=20)
        tbl = ax.table(cellText=chunk.values, colLabels=headers, loc="upper center", cellLoc="center")
        tbl.auto_set_font_size(False)
        tbl.set_fontsize(8)
        tbl.scale(1, 1.4)
        pdf.savefig(fig)
        plt.close(fig)


def add_protein_page(pdf, row, plots_dir: Path, sensitivity: pd.DataFrame | None):
    protein_id, symbol = row["protein_id"], row["hgnc_symbol"]
    safe_id = safe_name(protein_id)
    regional = plots_dir / f"{safe_id}_regional.png"
    scatter = plots_dir / f"{safe_id}_mr_scatter.png"
    zz = plots_dir / f"{safe_id}_zz_plot.png"
    heidi = plots_dir / f"{safe_id}_heidi_plot.png"

    heidi_p = row.get("heidi_pvalue")
    heidi_str = "NA" if heidi_p is None or pd.isna(heidi_p) else f"{heidi_p:.2e}"
    fig = plt.figure(figsize=(8.5, 11))
    header_lines = [
        f"{symbol}  ({protein_id})",
        f"MR: {row['method']}, n={row['nsnp']}, beta={row['b']:.3g}, p={row['pval']:.2e}   |   "
        f"coloc PP4={row['PP.H4.abf']:.3f}  PP3={row['PP.H3.abf']:.3f}   |   HEIDI p={heidi_str}",
    ]
    featured_bp = row.get("featured_window_bp")
    is_primary = row.get("is_primary_window")
    if featured_bp is not None and not pd.isna(featured_bp) and is_primary is False:
        header_lines.append(f"Plots shown at {int(featured_bp) // 1000}kb window "
                             f"- not of interest at the default window (see sensitivity line below)")
    # va="top" anchors the block's TOP at y=0.995 regardless of line count, so
    # the sensitivity line (and the regional plot below it) can be placed at
    # fixed offsets from that same anchor without the two overlapping - a
    # fixed y with the default va="center" broke for headers of different
    # line counts (2 vs 3 lines) since suptitle centers on its anchor.
    fig.text(0.5, 0.995, "\n".join(header_lines), fontsize=9.5, ha="center", va="top")
    top_of_next = 0.995 - 0.022 * len(header_lines) - 0.012

    if sensitivity is not None:
        sub = sensitivity[sensitivity["protein_id"] == protein_id].sort_values("window_bp")
        if len(sub) > 0:
            parts = []
            for _, r in sub.iterrows():
                wlabel = f"{int(r['window_bp']) // 1000}kb"
                if pd.isna(r["n_variants"]) or r["n_variants"] == 0:
                    parts.append(f"{wlabel}: no variants")
                else:
                    pp4 = "NA" if pd.isna(r["PP.H4.abf"]) else f"{r['PP.H4.abf']:.3f}"
                    mrp = "NA" if pd.isna(r["mr_pval"]) else f"{r['mr_pval']:.2e}"
                    parts.append(f"{wlabel}: PP4={pp4}, MR p={mrp}")
            fig.text(0.5, top_of_next, "Window sensitivity — " + "   |   ".join(parts),
                      fontsize=7.5, ha="center", va="top", color="#444")
            top_of_next -= 0.02

    if regional.exists():
        ax1 = fig.add_axes([0.08, 0.50, 0.84, min(0.40, top_of_next - 0.50)])
        ax1.imshow(plt.imread(regional), interpolation="none")
        ax1.axis("off")

    # three bottom panels, side by side
    panels = [scatter, zz, heidi]
    xs = [0.03, 0.36, 0.69]
    for path, x in zip(panels, xs):
        if path.exists():
            ax = fig.add_axes([x, 0.03, 0.30, 0.42])
            ax.imshow(plt.imread(path), interpolation="none")
            ax.axis("off")

    # dpi here controls the rasterized resolution of the embedded PNGs inside
    # the PDF page - without it matplotlib defaults to ~100dpi regardless of
    # how high-res the source PNGs are, which is the actual cause of blurry
    # images in the report even when the source plots are already hi-res.
    pdf.savefig(fig, dpi=300)
    plt.close(fig)


PAGES_PER_PART = 20


def join_pdfs(parts, out_path: Path):
    import pymupdf
    merged = pymupdf.open()
    for part in parts:
        with pymupdf.open(part) as src:
            merged.insert_pdf(src)
    merged.save(out_path)
    merged.close()
    for part in parts:
        part.unlink()


def write_null_report(out_path: Path, trait_view, outcome_label, sensitivity, pp4_threshold):
    """No protein qualified in any window: report every candidate's best values."""
    from matplotlib.backends.backend_pdf import PdfPages
    n_tested = sensitivity["protein_id"].nunique()
    bonferroni = 0.05 / n_tested
    best = (sensitivity.groupby(["protein_id", "hgnc_symbol"], as_index=False)
            .agg(pp4=("PP.H4.abf", "max"), mrp=("mr_pval", "min"))
            .sort_values("pp4", ascending=False))
    cells = [[r.hgnc_symbol, "NA" if pd.isna(r.pp4) else f"{r.pp4:.3f}",
              "NA" if pd.isna(r.mrp) else f"{r.mrp:.2e}"] for r in best.itertuples()]
    with PdfPages(out_path) as pdf:
        add_title_page(pdf, trait_view, outcome_label, n_tested, 0, 0, pp4_threshold, bonferroni, sensitivity)
        for start in range(0, len(cells), 28):
            fig, ax = plt.subplots(figsize=(8.5, 11))
            ax.axis("off")
            ax.set_title("No protein qualified - best value per candidate across windows\n"
                         "(max PP4 and min MR p may come from different windows)", fontsize=11, pad=20)
            tbl = ax.table(cellText=cells[start:start + 28], colLabels=["Protein", "Max PP4", "Min MR p"],
                           loc="upper center", cellLoc="center")
            tbl.scale(1, 1.4)
            pdf.savefig(fig)
            plt.close(fig)
    print(f"{n_tested} proteins tested, 0 of interest, 0 strict hits")
    print(f"Report -> {out_path} (null result)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trait-view", required=True)
    ap.add_argument("--outcome-label", default=None, help="default: --trait-view")
    ap.add_argument("--pp4-threshold", type=float, default=0.5)
    ap.add_argument("--results-dir", default=None, help="default: db/results/<trait-view>")
    ap.add_argument("--input-dir", default=None, help="default: db/coloc_mr_inputs/<trait-view>")
    ap.add_argument("--out", default=None, help="default: <results-dir>/report.pdf")
    args = ap.parse_args()

    outcome_label = args.outcome_label or args.trait_view
    results_dir = Path(args.results_dir) if args.results_dir else ROOT / "db" / "results" / args.trait_view
    input_dir = Path(args.input_dir) if args.input_dir else ROOT / "db" / "coloc_mr_inputs" / args.trait_view
    plots_dir = results_dir / "plots"
    out_path = Path(args.out) if args.out else results_dir / "report.pdf"

    sensitivity = load_sensitivity(results_dir)
    if sensitivity is not None and not (results_dir / "coloc_results.csv").exists():
        write_null_report(out_path, args.trait_view, outcome_label, sensitivity, args.pp4_threshold)
        return
    combined = load_combined(results_dir)
    bonferroni = combined["p_bonferroni_threshold"].iloc[0]
    # in window-sweep mode `combined` holds only qualifying proteins; the sweep file has all of them
    n_tested = sensitivity["protein_id"].nunique() if sensitivity is not None else len(combined)

    interesting = combined[(combined["pval"] < bonferroni) | (combined["PP.H4.abf"] > args.pp4_threshold)]
    strict_hits = combined[(combined["pval"] < bonferroni) & (combined["PP.H4.abf"] > 0.8)]
    print(f"{n_tested} proteins tested, {len(interesting)} of interest, {len(strict_hits)} strict hits")
    if sensitivity is not None:
        n_rescued = 0
        if "is_primary_window" in combined.columns:
            n_rescued = int((~combined["is_primary_window"].fillna(True)).sum())
        print(f"Window sensitivity data present ({sensitivity['window_bp'].nunique()} window sizes tested); "
              f"{n_rescued} protein(s) only qualify at a wider-than-default window")

    print("Ensuring Z x Z plots exist for proteins of interest...")
    for _, row in interesting.iterrows():
        ensure_zz_plot(row["protein_id"], row["hgnc_symbol"], outcome_label, input_dir, plots_dir)

    from matplotlib.backends.backend_pdf import PdfPages
    # PdfPages holds every embedded image in memory until it closes, so write
    # the report in small parts and join them (large traits have 100s of pages).
    n_rescued = int((~combined["is_primary_window"].fillna(True)).sum()) if "is_primary_window" in combined.columns else 0
    parts = [out_path.with_name(f"{out_path.stem}.part000.pdf")]
    with PdfPages(parts[0]) as pdf:
        add_title_page(pdf, args.trait_view, outcome_label, n_tested, len(interesting),
                        len(strict_hits), args.pp4_threshold, bonferroni, sensitivity, n_rescued)
        add_summary_table(pdf, combined)
    for start in range(0, len(interesting), PAGES_PER_PART):
        parts.append(out_path.with_name(f"{out_path.stem}.part{len(parts):03d}.pdf"))
        with PdfPages(parts[-1]) as pdf:
            for _, row in interesting.iloc[start:start + PAGES_PER_PART].iterrows():
                add_protein_page(pdf, row, plots_dir, sensitivity)
        gc.collect()
    join_pdfs(parts, out_path)

    print(f"Report -> {out_path} ({len(interesting)} protein pages)")


if __name__ == "__main__":
    main()
