#!/usr/bin/env python3
"""
For each candidate protein (from a find_overlaps.py output CSV, restricted to
proteins actually loaded in `assoc`), pull the full cis-window regional pQTL
summary stats and the matching region from an outcome trait already
registered in the catalog, harmonize alleles, and write one merged CSV per
protein under db/coloc_mr_inputs/<trait-view>/<protein_id_safe>.csv for the R
coloc/MR step (run_coloc_mr.R) to consume.

Harmonization: match on rsid (both sides must have it - build_gwas_parquet.py
backfills rsid/pos19/pos38 for any trait it loads). Where the outcome's
ref/alt is the exposure's alt/ref (allele swap), the outcome beta and af are
flipped so both datasets share the same effect allele.

Usage:
    python3 prepare_coloc_mr_inputs.py --trait-view gscan_drinksperweek \\
      --candidates-csv db/gscan_drinksperweek_candidate_proteins.csv
"""
import argparse
import re
from pathlib import Path

import duckdb
import pandas as pd

CATALOG_PATH = "/Users/josh/.ukbppp/catalog.duckdb"


def safe_name(protein_id: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", protein_id)


def harmonize(exp: pd.DataFrame, out: pd.DataFrame) -> pd.DataFrame:
    """exp, out both indexed by rsid; align outcome alleles/beta to exposure's.

    rsid is assumed unique per dataset - but real GWAS files (especially
    ones with many indels/multi-allelic sites, or merged historical rsids)
    sometimes have the same rsid pointing to genuinely different variants
    (same or nearby position, different allele pair). Merging on rsid without
    deduplicating first can silently fan out and hand coloc.abf duplicate
    "snp" entries, which it rejects outright - and did, for 757/778 proteins
    on the first real coloc.abf run against a GWAS-SSF file with this
    behavior. Since we can't safely determine which allele pairing is "the"
    variant when a dataset itself is internally ambiguous, drop every
    duplicated rsid from BOTH sides before merging - a handful of ambiguous
    variants lost per protein, never a silently-wrong or duplicated row.
    """
    exp = exp.drop_duplicates(subset="rsid", keep=False)
    out = out.drop_duplicates(subset="rsid", keep=False)
    m = exp.merge(out, on="rsid", how="inner", suffixes=("_exp", "_out"))
    same = (m["ref_exp"] == m["ref_out"]) & (m["alt_exp"] == m["alt_out"])
    swapped = (m["ref_exp"] == m["alt_out"]) & (m["alt_exp"] == m["ref_out"])
    m = m[same | swapped].copy()
    flip = swapped & ~same
    m.loc[flip, "beta_out"] = -m.loc[flip, "beta_out"]
    m.loc[flip, "af_out"] = 1 - m.loc[flip, "af_out"]
    m["effect_allele"] = m["alt_exp"]
    m["other_allele"] = m["ref_exp"]
    return m


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trait-view", required=True,
                     help="catalog view name for the outcome trait (e.g. gscan_drinksperweek)")
    ap.add_argument("--candidates-csv", required=True,
                     help="output of find_overlaps.py --trait-view <same trait>")
    ap.add_argument("--cis-window-bp", type=int, default=150_000,
                     help="+/- window around each protein's gene body to pull (default 150kb, "
                          "i.e. a 300kb window - narrow enough to avoid coloc.abf's multi-signal-window "
                          "PP4-under-calling issue in most loci; widen with e.g. 1000000 if a locus "
                          "genuinely needs more context - see docs). If you plan to run "
                          "run_coloc_mr.R's --window-sizes sensitivity sweep, set this to the WIDEST "
                          "radius you'll test (e.g. 1000000 for a 150k/500k/1M sweep) - the R script "
                          "subsets this same extraction down to each smaller radius itself, it does "
                          "not re-query the catalog per window size.")
    ap.add_argument("--out-dir", default=None,
                     help="default: db/coloc_mr_inputs/<trait-view>")
    args = ap.parse_args()
    out_dir = Path(args.out_dir) if args.out_dir else Path(f"/Volumes/Elements/protein_PPP/db/coloc_mr_inputs/{args.trait_view}")

    con = duckdb.connect(CATALOG_PATH, read_only=True)
    candidates = pd.read_csv(args.candidates_csv)
    # sig_hits has the identical protein_id set as assoc (both are written
    # together in build_assoc_batch.py) but is ~1000x smaller, so this scan
    # takes seconds instead of the ~1hr a full `assoc` scan takes once the
    # full 2940-protein/47B-row database is loaded.
    loaded = set(con.sql("SELECT DISTINCT protein_id FROM sig_hits").df()["protein_id"])
    candidates = candidates[candidates["protein_id"].isin(loaded)]
    not_loaded = set(pd.read_csv(args.candidates_csv)["protein_id"]) - loaded
    if not_loaded:
        print(f"{len(not_loaded)} candidate protein(s) not yet loaded in `assoc`, skipping "
              f"(load with build_assoc_batch.py first): {sorted(not_loaded)[:5]}{' ...' if len(not_loaded) > 5 else ''}")

    out_dir.mkdir(parents=True, exist_ok=True)
    manifest = []
    for protein_id, grp in candidates.groupby("protein_id"):
        gene = con.sql(f"""
            SELECT gene_chr, gene_start, gene_end, hgnc_symbol FROM protein
            WHERE protein_id = '{protein_id}'
        """).fetchone()
        chrom, start, end, symbol = gene
        lo, hi = start - args.cis_window_bp, end + args.cis_window_bp

        exp = con.sql(f"""
            SELECT rsid, pos19, pos38, ref, alt, af_alt AS af, beta, se, log10p, n
            FROM assoc WHERE protein_id = '{protein_id}' AND chrom = '{chrom}'
              AND pos38 BETWEEN {lo} AND {hi} AND rsid IS NOT NULL
        """).df()
        if exp.empty:
            print(f"{protein_id} ({symbol}): 0 exposure variants in cis window - skipped")
            continue
        # Filter the outcome by the EXPOSURE's own observed hg19 positions
        # (pos19, already build-converted for these exact rows) rather than
        # by re-deriving hg19 bounds from the hg38 gene window (lo/hi). Some
        # loci have a large (100kb+), near-constant, locus-specific hg19/hg38
        # coordinate offset - almost certainly a GRCh37->GRCh38 assembly
        # patch at that spot - and reusing hg38-derived lo/hi to filter pos19
        # silently drops all outcome variants once the window radius is
        # narrower than that offset. Confirmed on TSPAN1 (~+466kb constant
        # offset) and LIF (~+396kb): both got "0 overlapping variants" at the
        # 150kb default despite having real, strong signal - only the old
        # 1Mb window happened to be wide enough to absorb the mismatch by
        # accident. See gotcha #11 in docs/gscan_coloc_mr_pipeline.md.
        outc_lo, outc_hi = int(exp["pos19"].min()), int(exp["pos19"].max())
        outc = con.sql(f"""
            SELECT rsid, pos19, effect_allele AS alt, other_allele AS ref, eaf AS af, beta, se, pvalue, log10p, n
            FROM {args.trait_view} WHERE chrom = '{chrom}'
              AND pos19 BETWEEN {outc_lo} AND {outc_hi} AND rsid IS NOT NULL AND rsid != '.'
        """).df()

        merged = harmonize(exp, outc)
        if merged.empty:
            print(f"{protein_id} ({symbol}): 0 overlapping variants in cis window - skipped")
            continue

        out_path = out_dir / f"{safe_name(protein_id)}.csv"
        cols = {
            "rsid": "rsid", "pos19_exp": "pos19", "effect_allele": "effect_allele",
            "other_allele": "other_allele",
            "beta_exp": "beta_exposure", "se_exp": "se_exposure", "af_exp": "eaf_exposure",
            "log10p_exp": "log10p_exposure", "n_exp": "n_exposure",
            "beta_out": "beta_outcome", "se_out": "se_outcome", "af_out": "eaf_outcome",
            "pvalue": "pval_outcome", "log10p_out": "log10p_outcome", "n_out": "n_outcome",
        }
        merged = merged.rename(columns=cols)
        merged["protein_id"] = protein_id
        merged["hgnc_symbol"] = symbol
        merged["chrom"] = chrom
        # gene_start/gene_end (not window-widened) let run_coloc_mr.R re-derive
        # any narrower window from this same extraction via pos38 - see its
        # --window-sizes sensitivity-sweep mode
        merged["gene_start"] = start
        merged["gene_end"] = end
        merged.to_csv(out_path, index=False)
        manifest.append({"protein_id": protein_id, "hgnc_symbol": symbol,
                          "n_variants": len(merged), "path": str(out_path)})
        print(f"{protein_id} ({symbol}): {len(merged)} harmonized variants -> {out_path}")

    pd.DataFrame(manifest).to_csv(out_dir / "_manifest.csv", index=False)
    print(f"\n{len(manifest)} proteins prepared -> {out_dir}/_manifest.csv")


if __name__ == "__main__":
    main()
