#!/usr/bin/env python3
"""
Fine-mapping step, part 3: merge shard outputs of run_finemap.R, annotate credible sets with nearby genes,
and write a PDF report (one summary page + one page per locus).

Reads   <results-dir>/{pip_table,credible_sets,locus_summary}[_shardN].csv  and plots/<locus>.png
Writes  <results-dir>/{pip_table,credible_sets,locus_summary}.csv (merged),
        <results-dir>/credible_sets_annotated.csv, <results-dir>/finemap_report.pdf

Gene annotation: for every credible set, genes whose transcription start lies inside the set's span, plus the
gene nearest to the set's top-PIP variant (hg38 TSS from the GTEx gene tables via gtex_store.py). Nearest gene
is only a pointer - a credible set does not say which gene it acts on.

Usage:
    python3 scripts/generate_finemap_report.py --results-dir db/results/aud_eur_aug2023_finemap \\
        --trait-label "Alcohol Use Disorder"
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))


def merge_shards(results: Path, stem: str) -> pd.DataFrame:
    files = sorted(p for p in results.glob(f"{stem}*.csv") if p.stem == stem or p.stem.startswith(f"{stem}_shard"))
    if not files:
        return pd.DataFrame()
    df = pd.concat([pd.read_csv(p) for p in files], ignore_index=True)
    for p in files:
        if p.stem != stem:
            p.unlink()
    df.to_csv(results / f"{stem}.csv", index=False)
    return df


def gene_table() -> pd.DataFrame:
    import gtex_store as gs  # noqa: E402
    frames = []
    for t in ("Whole_Blood", "Brain_Cortex", "Liver"):
        try:
            frames.append(gs.tissue_genes(t)[["gene_id", "hgnc_symbol", "chrom", "tss"]])
        except Exception:
            continue
    if not frames:
        return pd.DataFrame(columns=["gene_id", "hgnc_symbol", "chrom", "tss"])
    g = pd.concat(frames).drop_duplicates("gene_id")
    # drop clone-style/antisense names so the annotation stays readable; they remain in GTEx itself
    named = ~g.hgnc_symbol.str.match(r"^(RP\d+-|CT[ABCD]-|AC\d{6}|AL\d{6}|AP\d{6}|LINC|RN7|RNU|Y_RNA)", na=False)
    return g[named].reset_index(drop=True)


def annotate(cs: pd.DataFrame, locus_chrom: dict, genes: pd.DataFrame) -> pd.DataFrame:
    inside, nearest = [], []
    for _, r in cs.iterrows():
        g = genes[genes.chrom == str(locus_chrom.get(r.locus, ""))]
        if g.empty:
            inside.append(""); nearest.append(""); continue
        ins = g[(g.tss >= r.span_start) & (g.tss <= r.span_end)].hgnc_symbol.tolist()
        d = (g.tss - r.lead_pos).abs()
        j = d.idxmin()
        inside.append(",".join(ins))
        nearest.append(f"{g.loc[j, 'hgnc_symbol']} ({int(d[j] / 1000)} kb)")
    cs = cs.copy()
    cs["genes_with_tss_in_set"] = inside
    cs["nearest_gene_to_lead"] = nearest
    return cs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results-dir", required=True)
    ap.add_argument("--trait-label", default="")
    ap.add_argument("--input-dir", default=None, help="prepare_finemap_inputs.py output (for chromosome lookup)")
    args = ap.parse_args()
    res = Path(args.results_dir)

    pips = merge_shards(res, "pip_table")
    cs = merge_shards(res, "credible_sets")
    summ = merge_shards(res, "locus_summary")
    if summ.empty:
        sys.exit(f"No fine-mapping results in {res}")

    chrom = {}
    if args.input_dir and (Path(args.input_dir) / "_manifest.csv").exists():
        m = pd.read_csv(Path(args.input_dir) / "_manifest.csv")
        chrom = dict(zip(m.locus, m.chrom.astype(str)))
    if not cs.empty:
        cs = annotate(cs, chrom, gene_table()) if chrom else cs
        cs.to_csv(res / "credible_sets_annotated.csv", index=False)

    # ---- PDF ----
    import fitz  # PyMuPDF

    doc = fitz.open()
    W, H = 842, 595  # A4 landscape
    page = doc.new_page(width=W, height=H)
    y = 40
    page.insert_text((40, y), f"Fine-mapping: {args.trait_label or res.name}", fontsize=18); y += 24
    ok = summ[summ.status == "ok"] if "status" in summ else summ
    good = cs[cs.locus_status == "ok"] if ("locus_status" in cs and not cs.empty) else cs
    n_unsupported = int((~good["marginal_support"].astype(bool)).sum()) if ("marginal_support" in good and len(good)) else 0
    if "marginal_support" in good and len(good):
        good = good[good["marginal_support"].astype(bool)]
    lines = [f"{len(summ)} loci; {len(ok)} reliable; {len(good)} credible sets in reliable loci "
             f"({int((good['size'] == 1).sum()) if len(good) else 0} with a single variant).",
             f"{n_unsupported} further set(s) have no variant with marginal p < 1e-4 and are most likely LD artefacts (marked below).",
             "SuSiE-RSS with 1000G EUR LD (503 samples); 95% credible sets; one set = one independent signal.",
             "Variants with much lower per-variant N than the locus maximum are dropped (they break LD matching).",
             "A credible set says which VARIANTS likely carry a signal - not which GENE it acts on.", ""]
    for ln in lines:
        page.insert_text((40, y), ln, fontsize=10); y += 14
    tbl = summ.copy()
    keep = [c for c in ["locus", "status", "n_input", "n_in_ld_reference", "n_dropped_low_n", "n_signals", "s_rss", "top_rsid", "top_pip"] if c in tbl]
    tbl = tbl[keep].copy()
    tbl["status"] = tbl["status"].astype(str).str.slice(0, 34)
    if "top_pip" in tbl:
        tbl["top_pip"] = tbl.top_pip.astype(float).round(2)
    cols = list(tbl.columns); xs = [40 + i * 90 for i in range(len(cols))]
    xs = [40, 170, 330, 390, 470, 540, 590, 640, 740][: len(cols)]
    for x, c in zip(xs, cols):
        page.insert_text((x, y), c, fontsize=7.5)
    y += 11
    for _, r in tbl.head(36).iterrows():
        if y > H - 30:
            page = doc.new_page(width=W, height=H); y = 40
        for x, c in zip(xs, cols):
            v = r[c]
            page.insert_text((x, y), "" if pd.isna(v) else str(v), fontsize=7)
        y += 10
    if len(tbl) > 36:
        page.insert_text((40, min(y + 8, H - 12)), f"... {len(tbl) - 36} more loci in locus_summary.csv", fontsize=8)

    for locus in summ.locus:
        png = res / "plots" / f"{locus}.png"
        if not png.exists():
            continue
        page = doc.new_page(width=W, height=H)
        page.insert_text((40, 30), f"{locus}", fontsize=13)
        st = summ.loc[summ.locus == locus].iloc[0]
        page.insert_text((40, 46), f"status: {st.get('status')}   signals: {st.get('n_signals')}   LD/z consistency s = {st.get('s_rss')}", fontsize=8.5)
        page.insert_image(fitz.Rect(40, 56, 520, 56 + 480 * 800 / 1400 * 1.0 + 100), filename=str(png))
        if not cs.empty:
            sub = cs[cs.locus == locus]
            yy = 70
            for _, r in sub.iterrows():
                flag = "" if bool(r.get("marginal_support", True)) else " [NOT SUPPORTED: min p in set %.1e, likely LD artefact]" % r.get("min_p_in_set", float("nan"))
                txt = [f"Set {int(r.cs)}{flag}: {int(r['size'])} variant(s), lead {r.lead_rsid} (PIP {r.lead_pip:.2f}, p {r.lead_p:.1e}), purity r>={r.purity_min_abs_r:.2f}",
                       f"   span {int(r.span_start):,}-{int(r.span_end):,}; genes with TSS inside: {r.get('genes_with_tss_in_set', '') or 'none'}; nearest to lead: {r.get('nearest_gene_to_lead', '')}"]
                for t in txt:
                    page.insert_text((530, yy), t[:62], fontsize=6.8); yy += 9
                    if len(t) > 62:
                        page.insert_text((530, yy), t[62:124], fontsize=6.8); yy += 9
                yy += 4
                if yy > H - 20:
                    break
    out = res / "finemap_report.pdf"
    doc.save(out)
    print(f"Report -> {out} ({doc.page_count} pages)")


if __name__ == "__main__":
    main()
