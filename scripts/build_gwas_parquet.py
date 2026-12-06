#!/usr/bin/env python3
"""
General-purpose ETL: turn ANY GWAS summary stats file into a chromosome-
partitioned Parquet dataset in the same layout as everything else in this
project (db/outcome_gwas/<trait>/chrom=N/*.parquet), register it as a view in
the local DuckDB catalog, and - where possible - backfill both hg19 and hg38
positions via a join against variant_map, so it's immediately joinable
against the UKB-PPP pQTL data (or any other trait already loaded) by rsid or
position with no extra harmonization step.

Column names vary by consortium, so tell it what your columns are called:

    python3 build_gwas_parquet.py my_trait.tsv.gz --trait-name MyTrait \\
      --build hg19 --chrom-col CHR --pos-col BP --rsid-col SNP \\
      --effect-allele-col A1 --other-allele-col A2 --eaf-col FREQ \\
      --beta-col BETA --se-col SE --pval-col P --n-col N

Or use a preset for a format this project has already seen:

    python3 build_gwas_parquet.py DrinksPerWeek.txt.gz --trait-name gscan_drinksperweek --preset gscan

Column names are matched case-insensitively against common aliases first
(--*-col flags always win if given); run with --dry-run to see what it
inferred before committing to a full parse.

Same read/write split as the rest of this project's ETL scripts: DuckDB for
reads/transforms only, pyarrow/pandas for writes - this SMB share doesn't
support the file locks DuckDB's own writer needs (see build_assoc_batch.py).
"""
import argparse
import math
import re
import sys
from pathlib import Path

import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

ROOT = Path("/Volumes/Elements/protein_PPP")
DB_DIR = ROOT / "db"
VARIANT_MAP_DIR = DB_DIR / "variant_map"
CATALOG_PATH = "/Users/josh/.ukbppp/catalog.duckdb"

# source-column-name (lowercased) -> standard field, tried in order per field
ALIASES = {
    "chrom": ["chr", "chrom", "chromosome", "#chrom"],
    "pos": ["pos", "bp", "position", "base_pair_location", "pos19", "pos38"],
    "rsid": ["rsid", "snp", "rs_id", "variant_id", "id", "markername"],
    "effect_allele": ["alt", "ea", "effect_allele", "a1", "allele1", "effect_allele_1"],
    "other_allele": ["ref", "oa", "other_allele", "a2", "allele0", "allele2", "nea"],
    "eaf": ["af", "eaf", "freq", "maf", "effect_allele_frequency", "a1freq"],
    "beta": ["beta", "effect", "b"],
    "se": ["se", "stderr", "standard_error"],
    "pval": ["pvalue", "p", "pval", "p_value", "p_bolt_lmm"],
    "n": ["n", "samplesize", "sample_size", "neff", "effective_n"],
}

PRESETS = {
    "gscan": {
        "chrom_col": "CHROM", "pos_col": "POS", "rsid_col": "RSID",
        "effect_allele_col": "ALT", "other_allele_col": "REF", "eaf_col": "AF",
        "beta_col": "BETA", "se_col": "SE", "pval_col": "PVALUE", "n_col": "N",
        "build": "hg19", "delim": "\t",
    },
}


def sniff_header(path: str, delim: str) -> list[str]:
    con = duckdb.connect()
    df = con.sql(f"SELECT * FROM read_csv('{path}', delim='{delim}', header=true) LIMIT 0").df()
    return list(df.columns)


def resolve_column(field: str, explicit: str | None, header: list[str]) -> str | None:
    if explicit:
        if explicit not in header:
            raise ValueError(f"--{field}-col '{explicit}' not found in file header: {header}")
        return explicit
    lower_map = {h.lower(): h for h in header}
    for alias in ALIASES.get(field, []):
        if alias in lower_map:
            return lower_map[alias]
    return None


def normalize_chrom_expr(col: str) -> str:
    # strip an optional "chr" prefix, uppercase X/Y/MT, leave plain numbers as-is.
    # CAST to VARCHAR first - DuckDB's CSV sniffer infers a BIGINT column when
    # every value in the sample happens to be numeric (e.g. an autosomes-only
    # file with no chrX rows), and regexp_replace requires VARCHAR input.
    return f"upper(regexp_replace(CAST({col} AS VARCHAR), '^[Cc][Hh][Rr]', ''))"


def real_parquet_files(directory: Path) -> list[str]:
    return [str(p) for p in sorted(directory.glob("*.parquet")) if not p.name.startswith("._")]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", help="path to the summary stats file (plain or .gz)")
    ap.add_argument("--trait-name", required=True, help="short id, used as output dir / catalog view name")
    ap.add_argument("--preset", choices=list(PRESETS), help="use a known column layout")
    ap.add_argument("--build", choices=["hg19", "hg38"], help="genome build of --pos-col")
    ap.add_argument("--delim", default=None, help="field delimiter (default: sniff tab, else whitespace)")
    ap.add_argument("--chrom-col"); ap.add_argument("--pos-col"); ap.add_argument("--rsid-col")
    ap.add_argument("--effect-allele-col"); ap.add_argument("--other-allele-col")
    ap.add_argument("--eaf-col"); ap.add_argument("--beta-col"); ap.add_argument("--se-col")
    ap.add_argument("--pval-col"); ap.add_argument("--n-col")
    ap.add_argument("--n-constant", type=int, default=None,
                     help="fixed sample size to use for every row, for files with no per-row N column "
                          "(e.g. many GWAS-SSF case-control files where N is study-level, not per-variant)")
    ap.add_argument("--out-dir", default=None, help="default: db/outcome_gwas/<trait-name>")
    ap.add_argument("--no-enrich", action="store_true",
                     help="skip backfilling pos19/pos38 via variant_map join")
    ap.add_argument("--no-catalog", action="store_true", help="skip registering a catalog view")
    ap.add_argument("--dry-run", action="store_true", help="print resolved columns and exit")
    args = ap.parse_args()

    preset = PRESETS.get(args.preset, {})
    delim = args.delim or preset.get("delim") or ("\t" if str(args.input).endswith((".tsv", ".tsv.gz", ".txt", ".txt.gz")) else None)
    build = args.build or preset.get("build")
    if not build:
        sys.exit("--build hg19|hg38 is required (or use a --preset that sets it)")

    if delim is None:
        header_line = duckdb.connect().sql(f"SELECT * FROM read_text('{args.input}') LIMIT 1").fetchone()[0]
        delim = "\t" if "\t" in header_line else r"\s+"

    header = sniff_header(args.input, delim if delim != r"\s+" else " ")
    cols = {}
    for field, flag in [
        ("chrom", args.chrom_col or preset.get("chrom_col")),
        ("pos", args.pos_col or preset.get("pos_col")),
        ("rsid", args.rsid_col or preset.get("rsid_col")),
        ("effect_allele", args.effect_allele_col or preset.get("effect_allele_col")),
        ("other_allele", args.other_allele_col or preset.get("other_allele_col")),
        ("eaf", args.eaf_col or preset.get("eaf_col")),
        ("beta", args.beta_col or preset.get("beta_col")),
        ("se", args.se_col or preset.get("se_col")),
        ("pval", args.pval_col or preset.get("pval_col")),
        ("n", args.n_col or preset.get("n_col")),
    ]:
        cols[field] = resolve_column(field, flag, header)

    print("Resolved columns:")
    for field in ["chrom", "pos", "rsid", "effect_allele", "other_allele", "eaf", "beta", "se", "pval", "n"]:
        flag = f"--{field.replace('_', '-')}-col" if field not in ("pos", "eaf", "pval") else {
            "pos": "--pos-col", "eaf": "--eaf-col", "pval": "--pval-col"}[field]
        if field == "n" and not cols["n"] and args.n_constant is not None:
            status = f"NOT FOUND, using --n-constant {args.n_constant} for every row"
        else:
            status = cols[field] if cols[field] else "NOT FOUND" + ("" if field in ("rsid", "n") else " (required)")
        print(f"  {field:15s} -> {status}")
    for required in ["chrom", "pos", "effect_allele", "other_allele", "beta", "se", "pval"]:
        if not cols[required]:
            sys.exit(f"\nCould not resolve required field '{required}'. Header was: {header}\n"
                      f"Pass --{required.replace('_', '-')}-col explicitly.")
    if args.dry_run:
        return

    out_dir = Path(args.out_dir) if args.out_dir else DB_DIR / "outcome_gwas" / args.trait_name
    delim_sql = delim.replace("\\", "\\\\")

    select_parts = [
        f"{normalize_chrom_expr(cols['chrom'])} AS chrom",
        f"CAST({cols['pos']} AS BIGINT) AS pos_native",
        f"{cols['rsid']} AS rsid" if cols["rsid"] else "NULL AS rsid",
        f"{cols['effect_allele']} AS effect_allele",
        f"{cols['other_allele']} AS other_allele",
        f"CAST({cols['eaf']} AS DOUBLE) AS eaf" if cols["eaf"] else "NULL AS eaf",
        f"CAST({cols['beta']} AS DOUBLE) AS beta",
        f"CAST({cols['se']} AS DOUBLE) AS se",
        f"CAST({cols['pval']} AS DOUBLE) AS pvalue",
        f"CAST({cols['n']} AS BIGINT) AS n" if cols["n"]
        else (f"{args.n_constant} AS n" if args.n_constant is not None else "NULL AS n"),
    ]
    con = duckdb.connect()
    rel = con.sql(f"""
        SELECT {', '.join(select_parts)}
        FROM read_csv('{args.input}', delim='{delim_sql}', header=true,
                      types={{'{cols['chrom']}': 'VARCHAR'}})
        WHERE {cols['pval']} IS NOT NULL
    """)
    tbl = rel.to_arrow_table()
    print(f"\n{tbl.num_rows:,} rows read")

    pval = tbl.column("pvalue").to_numpy()
    n_zero = int((pval <= 0).sum())
    with np.errstate(divide="ignore"):
        log10p = -np.log10(pval)
    if n_zero:
        log10p = np.where(pval <= 0, 320.0, log10p)
        print(f"  ({n_zero} rows had pvalue<=0, log10p capped at 320)")
    tbl = tbl.append_column("log10p", pa.array(log10p, type=pa.float32()))

    # pos19/pos38 are always derived from columns read off the FINAL table
    # (post-join, if enrichment runs) - never from an array captured before a
    # join, since DuckDB does not guarantee a join preserves row order and a
    # pre-join array silently misaligns against the post-join row order.
    enriched_this_run = False
    if not args.no_enrich:
        con.register("raw", tbl)
        if cols["rsid"]:
            vm_files = []
            for chrom_dir in sorted(VARIANT_MAP_DIR.glob("chrom=*")):
                vm_files += real_parquet_files(chrom_dir)
            vm_glob = "[" + ", ".join(f"'{f}'" for f in vm_files) + "]"
            # variant_map occasionally has >1 row per rsid (multi-allelic/patched
            # entries) - collapse to one row per rsid first so this LEFT JOIN can
            # never fan out and change raw's row count.
            enriched = con.sql(f"""
                SELECT r.* EXCLUDE (rsid),
                       coalesce(r.rsid, v.rsid) AS rsid,
                       v.pos19 AS vm_pos19, v.pos38 AS vm_pos38
                FROM raw r
                LEFT JOIN (
                    SELECT rsid, any_value(pos19) AS pos19, any_value(pos38) AS pos38
                    FROM read_parquet({vm_glob}) GROUP BY rsid
                ) v ON r.rsid = v.rsid
            """).to_arrow_table()
            assert enriched.num_rows == tbl.num_rows, (
                f"enrichment join changed row count: {tbl.num_rows} -> {enriched.num_rows}")
            tbl = enriched
            enriched_this_run = True
            n_matched = pc.sum(pc.is_valid(tbl.column("vm_pos19") if build == "hg38" else tbl.column("vm_pos38"))).as_py()
            print(f"  {n_matched:,} / {tbl.num_rows:,} rows matched to variant_map by rsid "
                  f"(backfilled {'pos19' if build == 'hg38' else 'pos38'})")
        else:
            print("  no rsid column - skipping variant_map enrichment "
                  f"(only pos{'19' if build == 'hg19' else '38'} will be available)")

    pos19 = tbl.column("pos_native") if build == "hg19" else (tbl.column("vm_pos19") if enriched_this_run else None)
    pos38 = tbl.column("pos_native") if build == "hg38" else (tbl.column("vm_pos38") if enriched_this_run else None)
    if enriched_this_run:
        tbl = tbl.drop_columns(["vm_pos19", "vm_pos38"])

    tbl = tbl.append_column("pos19", pos19 if pos19 is not None else pa.nulls(tbl.num_rows, type=pa.int64()))
    tbl = tbl.append_column("pos38", pos38 if pos38 is not None else pa.nulls(tbl.num_rows, type=pa.int64()))
    tbl = tbl.append_column("trait", pa.array([args.trait_name] * tbl.num_rows, type=pa.string()))
    tbl = tbl.drop_columns(["pos_native"])

    for chrom_val in tbl.column("chrom").unique().to_pylist():
        chrom_tbl = tbl.filter(pc.equal(tbl.column("chrom"), chrom_val))
        out_sub = out_dir / f"chrom={chrom_val}"
        out_sub.mkdir(parents=True, exist_ok=True)
        out_path = out_sub / "part.parquet"
        pq.write_table(chrom_tbl, out_path, compression="zstd")
        (out_sub / "._part.parquet").unlink(missing_ok=True)
        print(f"  chrom={chrom_val}: {chrom_tbl.num_rows:,} rows -> {out_path}")

    if not args.no_catalog:
        cat = duckdb.connect(CATALOG_PATH)
        cat.execute(f"""
            CREATE OR REPLACE VIEW {args.trait_name} AS
            SELECT * FROM read_parquet('{out_dir}/chrom=*/*.parquet', hive_partitioning=1, hive_types={{'chrom':'VARCHAR'}})
        """)
        cat.close()
        print(f"\nRegistered view '{args.trait_name}' in {CATALOG_PATH}")

    print(f"\nDone. Query with: SELECT * FROM {args.trait_name} WHERE chrom='1' AND pos19 BETWEEN ... AND ...")


if __name__ == "__main__":
    main()
