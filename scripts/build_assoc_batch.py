#!/usr/bin/env python3
"""
Build a batch of the `assoc` Parquet dataset from UKB-PPP protein tar files.

Reads N protein tar files directly (no extraction to disk), streams each
per-chromosome .gz member, joins in rsid/pos19 from variant_map, and writes
one combined Parquet file per chromosome under db/assoc/chrom=<c>/batch_<id>.parquet

DuckDB is used only for reads (CSV/parquet), never for writing to the
external drive: the SMB mount doesn't support the file locks DuckDB's
writer requires, so output goes through pyarrow/pandas instead.

Usage:
    python3 build_assoc_batch.py --batch-id 0001 TAR_FILE [TAR_FILE ...]
    python3 build_assoc_batch.py --batch-id 0001 --glob "A*.tar" --limit 50
"""
import argparse
import glob as globmod
import gzip
import re
import sys
import tarfile
import time
from collections import defaultdict
from pathlib import Path

import duckdb
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

ROOT = Path("/Volumes/Elements/protein_PPP")
DB_DIR = ROOT / "db"
ASSOC_DIR = DB_DIR / "assoc"
SIG_HITS_DIR = DB_DIR / "sig_hits"
VARIANT_MAP_DIR = DB_DIR / "variant_map"

# Suggestive-significance cutoff (p<=1e-5) for the sig_hits index table. This
# table exists so "scan this protein genome-wide" / "find trans loci" queries
# stay fast (small table, no partition pruning needed) no matter how big the
# full assoc table gets. Query with a stricter threshold (e.g. genome-wide
# significance, p<=5e-8) at read time - this is just the floor baked into storage.
SIG_HITS_LOG10P_FLOOR = 5.0

MEMBER_RE = re.compile(r"discovery_chr([0-9XY]+)_.*\.gz$")
OID_RE = re.compile(r"(OID\d+)")


def _load_oid_to_protein_id() -> dict[str, str]:
    # Some protein names/UniProt IDs contain underscores themselves (e.g. the
    # EBI3_IL27 fusion protein), so tar filenames aren't reliably splittable
    # by position - OID is the one token guaranteed unique and unambiguous,
    # so resolve protein_id via a lookup against the protein dimension table.
    df = pq.read_table(DB_DIR / "protein.parquet", columns=["protein_id", "olink_id"]).to_pandas()
    return dict(zip(df["olink_id"], df["protein_id"]))

COLS = ["CHROM", "GENPOS", "ID", "ALLELE0", "ALLELE1", "A1FREQ", "INFO", "N",
        "TEST", "BETA", "SE", "CHISQ", "LOG10P", "EXTRA"]
DTYPES = {
    "GENPOS": "int32", "A1FREQ": "float32", "INFO": "float32", "N": "int32",
    "BETA": "float32", "SE": "float32", "CHISQ": "float32", "LOG10P": "float32",
    # CHROM/ALLELE0/ALLELE1 have only a handful of distinct values genome-wide
    # (23 chroms, {A,C,G,T,<indel>}) but pandas' default object dtype stores
    # each cell as a separate Python string with ~50-80 bytes of interpreter
    # overhead on top of the 1-2 actual bytes of content. `category` stores
    # these as small integer codes against a shared lookup table instead -
    # the difference between a batch of 75 proteins reading fine and one
    # silently getting OOM-killed mid-write (measured: >900MB/protein RSS
    # without this, for columns holding a few bytes of real information).
    "CHROM": "category", "ALLELE0": "category", "ALLELE1": "category",
}


def protein_id_from_tar_name(tar_path: Path, oid_to_protein_id: dict[str, str]) -> str:
    m = OID_RE.search(tar_path.stem)
    if not m:
        raise ValueError(f"No OID found in tar filename: {tar_path.name}")
    oid = m.group(1)
    if oid not in oid_to_protein_id:
        raise ValueError(f"OID {oid} (from {tar_path.name}) not found in protein.parquet")
    return oid_to_protein_id[oid]


def read_member(tar: tarfile.TarFile, member: tarfile.TarInfo, protein_id: str) -> pd.DataFrame:
    fobj = tar.extractfile(member)
    with gzip.GzipFile(fileobj=fobj) as gz:
        df = pd.read_csv(gz, sep=r"\s+", usecols=COLS, dtype=DTYPES)
    df.drop(columns=["TEST", "EXTRA"], inplace=True)
    df["protein_id"] = protein_id
    return df


def process_tars(tar_paths: list[Path]) -> dict[str, list[pd.DataFrame]]:
    oid_to_protein_id = _load_oid_to_protein_id()
    by_chrom: dict[str, list[pd.DataFrame]] = defaultdict(list)
    for i, tar_path in enumerate(tar_paths, 1):
        protein_id = protein_id_from_tar_name(tar_path, oid_to_protein_id)
        t0 = time.time()
        n_rows = 0
        with tarfile.open(tar_path, "r") as tar:
            for member in tar.getmembers():
                m = MEMBER_RE.search(member.name)
                if not m:
                    continue
                chrom = m.group(1)
                df = read_member(tar, member, protein_id)
                n_rows += len(df)
                by_chrom[chrom].append(df)
        print(f"[{i}/{len(tar_paths)}] {protein_id}: {n_rows:,} rows in {time.time()-t0:.1f}s",
              flush=True)
    return by_chrom


def real_parquet_files(directory: Path) -> list[str]:
    # The SMB share creates AppleDouble "._name.parquet" sidecar files that
    # match a naive "*.parquet" glob but aren't valid parquet - skip them.
    return [str(p) for p in sorted(directory.glob("*.parquet")) if not p.name.startswith("._")]


def join_variant_map(con: duckdb.DuckDBPyConnection, chrom: str, df: pd.DataFrame) -> pd.DataFrame:
    con.register("assoc_chunk", df)
    vm_files = real_parquet_files(VARIANT_MAP_DIR / f"chrom={chrom}")
    vm_glob = "[" + ", ".join(f"'{f}'" for f in vm_files) + "]"
    result = con.sql(f"""
        SELECT
            a.protein_id,
            a.ID AS variant_id,
            v.rsid,
            v.pos19,
            a.GENPOS AS pos38,
            a.ALLELE0 AS ref,
            a.ALLELE1 AS alt,
            a.A1FREQ AS af_alt,
            a.INFO AS info,
            a.N AS n,
            a.BETA AS beta,
            a.SE AS se,
            a.CHISQ AS chisq,
            a.LOG10P AS log10p
        FROM assoc_chunk a
        LEFT JOIN read_parquet({vm_glob}) v ON a.ID = v.variant_id
        ORDER BY pos38
    """).to_arrow_table()
    con.unregister("assoc_chunk")
    return result


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tars", nargs="*", help="tar file paths")
    ap.add_argument("--glob", help="glob pattern (relative to protein_PPP root) to select tars")
    ap.add_argument("--limit", type=int, help="max number of tars to process (with --glob)")
    ap.add_argument("--batch-id", required=True, help="identifier for this batch's output filename")
    args = ap.parse_args()

    if args.glob:
        tar_paths = sorted(ROOT.glob(args.glob))
        if args.limit:
            tar_paths = tar_paths[: args.limit]
    else:
        tar_paths = [Path(t) for t in args.tars]

    if not tar_paths:
        sys.exit("No tar files selected.")

    print(f"Processing {len(tar_paths)} tar files -> batch {args.batch_id}")
    by_chrom = process_tars(tar_paths)

    con = duckdb.connect()
    for chrom, dfs in sorted(by_chrom.items(), key=lambda kv: (len(kv[0]), kv[0])):
        df = pd.concat(dfs, ignore_index=True)
        tbl = join_variant_map(con, chrom, df)
        out_dir = ASSOC_DIR / f"chrom={chrom}"
        out_dir.mkdir(parents=True, exist_ok=True)
        out_path = out_dir / f"batch_{args.batch_id}.parquet"
        pq.write_table(tbl, out_path, compression="zstd")
        sidecar = out_dir / f"._batch_{args.batch_id}.parquet"
        sidecar.unlink(missing_ok=True)  # AppleDouble junk the SMB share creates on write
        print(f"  chrom={chrom}: {tbl.num_rows:,} rows -> {out_path}")

        sig_mask = pc.greater_equal(tbl.column("log10p"), SIG_HITS_LOG10P_FLOOR)
        sig_tbl = tbl.filter(sig_mask)
        sig_out_dir = SIG_HITS_DIR / f"chrom={chrom}"
        sig_out_dir.mkdir(parents=True, exist_ok=True)
        sig_out_path = sig_out_dir / f"batch_{args.batch_id}.parquet"
        pq.write_table(sig_tbl, sig_out_path, compression="zstd")
        (sig_out_dir / f"._batch_{args.batch_id}.parquet").unlink(missing_ok=True)
        print(f"    sig_hits (log10p>={SIG_HITS_LOG10P_FLOOR}): {sig_tbl.num_rows:,} rows -> {sig_out_path}")

    print("Done.")


if __name__ == "__main__":
    main()
