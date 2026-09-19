#!/usr/bin/env python3
"""
Find candidate GENES (not proteins) for eQTL-vs-disease coloc/MR, entirely
independent of the UKB-PPP protein panel: collapse the trait's genome-wide
significant SNPs to independent lead loci (reusing find_overlaps.py's
collapse_to_lead_loci, unmodified), then for a given GTEx tissue, check
every gene GTEx tested in that tissue for proximity to one of those loci.

This is the standalone-eQTL counterpart to find_overlaps.py - use it to find
disease-relevant genes that have NO measured protein in the UKB-PPP panel.
The panel covers ~2940 proteins; the vast majority of the ~20,000 protein-
coding genes are outside it, so a real disease-locus gene can be completely
invisible to the protein-anchored pipeline (find_overlaps.py ->
prepare_coloc_mr_inputs.py -> run_coloc_mr.R) even though GTEx has eQTL data
for it in some tissue.

No separate gene-coordinate table is needed: GTEx's `tss_distance` column is
(this SNP's position) - (this gene's TSS), so `pos - tss_distance` recovers
the TSS directly from the eQTL table itself, for any gene, in any tissue -
and matching lead loci in hg38 (GTEx's native build) rather than reusing the
outcome view's hg19 pos19 avoids gotcha #11's hg19/hg38 window-mismatch risk
outright rather than working around it.

Usage:
    python3 scripts/find_eqtl_overlaps.py --trait-view my_trait --tissue Whole_Blood
"""
import argparse
import sys
from pathlib import Path

import duckdb
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from find_overlaps import collapse_to_lead_loci  # noqa: E402 - reuse, unmodified

CATALOG_PATH = "/Users/josh/.ukbppp/catalog.duckdb"
GTEX_DIR = Path("/Volumes/Duckdbs/GTEX_duckdb")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trait-view", required=True)
    ap.add_argument("--tissue", required=True)
    ap.add_argument("--sig-p", type=float, default=5e-8)
    ap.add_argument("--locus-clump-bp", type=int, default=1_000_000)
    ap.add_argument("--window-bp", type=int, default=1_000_000,
                     help="how far a gene's TSS may sit from a trait locus to count as a candidate")
    ap.add_argument("--out", default=None,
                     help="default: db/<trait-view>_<tissue>_eqtl_candidate_genes.csv")
    args = ap.parse_args()
    out_path = args.out or f"db/{args.trait_view}_{args.tissue}_eqtl_candidate_genes.csv"

    gtex_path = GTEX_DIR / f"{args.tissue}.duckdb"
    if not gtex_path.exists():
        available = sorted(p.stem for p in GTEX_DIR.glob("*.duckdb"))
        raise SystemExit(f"No GTEx database for tissue '{args.tissue}' at {gtex_path}\nAvailable: {available}")

    con = duckdb.connect(CATALOG_PATH, read_only=True)
    con.sql(f"ATTACH '{gtex_path}' AS gtex (READ_ONLY)")

    trait_sig = con.sql(f"""
        SELECT chrom, pos38 AS pos19, rsid, log10p
        FROM {args.trait_view} WHERE pvalue < {args.sig_p}
    """).df()
    if trait_sig.empty:
        raise SystemExit(f"No rows in '{args.trait_view}' pass pvalue < {args.sig_p} - check the view/threshold.")
    leads = collapse_to_lead_loci(trait_sig, "log10p", args.locus_clump_bp)
    print(f"{args.trait_view}: {len(trait_sig)} genome-wide-sig SNPs -> {len(leads)} independent lead loci (hg38)")

    genes = con.sql("""
        SELECT e.gene_id, ANY_VALUE(g.gene_name) AS hgnc_symbol,
               regexp_replace(ANY_VALUE(e.chr), '^chr', '') AS chrom,
               ANY_VALUE(e.pos - e.tss_distance) AS tss
        FROM gtex.eqtls e JOIN gtex.genes g ON e.gene_id = g.gene_id
        GROUP BY e.gene_id
    """).df()
    print(f"{len(genes)} genes tested for eQTLs in {args.tissue}")

    rows = []
    for _, locus in leads.iterrows():
        nearby = genes[
            (genes.chrom == locus.chrom)
            & (genes.tss - args.window_bp <= locus.pos19)
            & (genes.tss + args.window_bp >= locus.pos19)
        ]
        for _, g in nearby.iterrows():
            rows.append({
                "trait_chrom": locus.chrom, "trait_pos38": locus.pos19, "trait_rsid": locus.rsid,
                "trait_log10p": locus.log10p, "gene_id": g.gene_id, "hgnc_symbol": g.hgnc_symbol,
                "tss": int(g.tss), "dist_bp": int(abs(g.tss - locus.pos19)), "tissue": args.tissue,
            })

    df = pd.DataFrame(rows).sort_values("trait_log10p", ascending=False)
    print(f"{len(df)} candidate gene-near-locus pairs in {args.tissue} "
          f"({df['gene_id'].nunique() if len(df) else 0} distinct genes)")
    df.to_csv(out_path, index=False)
    print(f"\nSaved -> {out_path}")


if __name__ == "__main__":
    main()
