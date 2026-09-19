#!/usr/bin/env python3
"""
Compact the assoc/sig_hits datasets: replace each chromosome's many
batch_NNNN.parquet files (one per ETL load batch - ~60+ files/chromosome
after loading the full 2940-protein panel in batches of 25) with a single
consolidated, position-sorted file per chromosome.

Why: DuckDB has to open and read the footer/row-group metadata of every
matching file for ANY query against a partition, even ones a position filter
would otherwise skip entirely via row-group pruning. At ~60 files/chromosome
over this SMB share, that per-file overhead measurably slows down repeated
per-protein queries (observed: minutes for a query that took <1s against the
2-file prototype dataset). One file per chromosome removes that overhead for
every future query, not just this pipeline's.

This is a big rewrite (assoc is ~1.1TB) - expect it to take hours, similar in
scale to the original full-database load. Run it in the background. Verifies
row counts match before removing old files, and processes one chromosome at
a time so a partial run leaves complete chromosomes finished and incomplete
ones untouched (rerunning skips chromosomes already compacted).

Usage:
    python3 scripts/compact_assoc.py                 # both assoc and sig_hits, all chromosomes
    python3 scripts/compact_assoc.py --dataset assoc --chrom 21   # just one, for testing
"""
import argparse
import time
from pathlib import Path

import duckdb
import pyarrow.parquet as pq

ROOT = Path("/Volumes/Elements/protein_PPP")
ALL_CHROMS = [str(i) for i in range(1, 23)] + ["X"]


def real_parquet_files(directory: Path) -> list[str]:
    return [str(p) for p in sorted(directory.glob("*.parquet")) if not p.name.startswith("._")]


def compact_chromosome(dataset_dir: Path, chrom: str) -> bool:
    chrom_dir = dataset_dir / f"chrom={chrom}"
    if not chrom_dir.exists():
        print(f"  chrom={chrom}: no directory, skipping")
        return False
    files = real_parquet_files(chrom_dir)
    if len(files) <= 1:
        print(f"  chrom={chrom}: already {len(files)} file(s), skipping")
        return False

    con = duckdb.connect()
    flist = "[" + ", ".join(f"'{f}'" for f in files) + "]"
    t0 = time.time()
    old_count = con.sql(f"SELECT count(*) FROM read_parquet({flist})").fetchone()[0]

    tbl = con.sql(f"SELECT * FROM read_parquet({flist}) ORDER BY protein_id, pos38").to_arrow_table()
    if tbl.num_rows != old_count:
        raise RuntimeError(f"chrom={chrom}: row count mismatch after load ({old_count} vs {tbl.num_rows}) - aborting")

    tmp_path = chrom_dir / "batch_compact_tmp.parquet"
    pq.write_table(tbl, tmp_path, compression="zstd")
    (chrom_dir / "._batch_compact_tmp.parquet").unlink(missing_ok=True)

    verify_count = con.sql(f"SELECT count(*) FROM read_parquet('{tmp_path}')").fetchone()[0]
    if verify_count != old_count:
        tmp_path.unlink()
        raise RuntimeError(f"chrom={chrom}: verification failed after write ({old_count} vs {verify_count}) - aborting, old files untouched")

    for f in files:
        Path(f).unlink()
        sidecar = Path(f).parent / f"._{Path(f).name}"
        sidecar.unlink(missing_ok=True)
    final_path = chrom_dir / "batch_0001.parquet"
    tmp_path.rename(final_path)

    print(f"  chrom={chrom}: {len(files)} files -> 1 file, {old_count:,} rows verified, "
          f"{time.time()-t0:.0f}s")
    return True


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", choices=["assoc", "sig_hits", "both"], default="both")
    ap.add_argument("--chrom", default=None, help="single chromosome (e.g. 21, X); default: all")
    args = ap.parse_args()

    chroms = [args.chrom] if args.chrom else ALL_CHROMS
    datasets = ["assoc", "sig_hits"] if args.dataset == "both" else [args.dataset]

    for ds in datasets:
        print(f"=== {ds} ===")
        dataset_dir = ROOT / "db" / ds
        for chrom in chroms:
            compact_chromosome(dataset_dir, chrom)

    print("\nDone.")


if __name__ == "__main__":
    main()
