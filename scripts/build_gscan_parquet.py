#!/usr/bin/env python3
"""
Convert a GSCAN-format outcome GWAS (tab-delimited, hg19, columns
CHROM POS RSID REF ALT AF STAT PVALUE BETA SE N EFFECTIVE_N ...) into
chromosome-partitioned Parquet, matching the layout used for the UKB-PPP
assoc table so the same query patterns/tools work on both.

DuckDB is used only for reads; writes go through pyarrow (this SMB share
doesn't support the file locks DuckDB's own writer needs - see build_assoc_batch.py).
"""
import argparse
import math
from pathlib import Path

import duckdb
import pyarrow.compute as pc
import pyarrow.parquet as pq

GENOME_WIDE_SIG_LOG10P = -math.log10(5e-8)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input", help="path to the .txt.gz GWAS file")
    ap.add_argument("--out-dir", required=True, help="output directory for partitioned parquet")
    ap.add_argument("--trait-name", required=True)
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    con = duckdb.connect()
    rel = con.sql(f"""
        SELECT
            CAST(CHROM AS VARCHAR) AS chrom,
            POS AS pos19,
            RSID AS rsid,
            REF AS ref,
            ALT AS alt,
            AF AS af,
            BETA AS beta,
            SE AS se,
            PVALUE AS pvalue,
            -log10(PVALUE) AS log10p,
            N AS n,
            EFFECTIVE_N AS effective_n,
            '{args.trait_name}' AS trait
        FROM read_csv('{args.input}', delim='\t', header=true)
        ORDER BY chrom, pos19
    """)
    tbl = rel.to_arrow_table()
    print(f"{tbl.num_rows:,} rows total")

    for chrom_val in tbl.column("chrom").unique().to_pylist():
        chrom_tbl = tbl.filter(pc.equal(tbl.column("chrom"), chrom_val))
        out_sub = out_dir / f"chrom={chrom_val}"
        out_sub.mkdir(parents=True, exist_ok=True)
        out_path = out_sub / "part.parquet"
        pq.write_table(chrom_tbl, out_path, compression="zstd")
        (out_sub / "._part.parquet").unlink(missing_ok=True)
        print(f"  chrom={chrom_val}: {chrom_tbl.num_rows:,} rows -> {out_path}")


if __name__ == "__main__":
    main()
