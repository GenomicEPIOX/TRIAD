#!/usr/bin/env python3
"""
Resumable driver: load every UKB-PPP protein tar not already in `assoc` into
the database, in batches, via build_assoc_batch.py. Meant to run unattended
for many hours (network-I/O-bound over the SMB share) - each batch runs as
its own subprocess, progress is checkpointed to db/etl_state.json after every
batch, and a batch that fails is retried once before being logged as failed
and cleaned up (see below) so the driver moves on rather than stalling the
whole multi-hour run on one bad batch.

Batch size: empirically, 75 proteins/batch reliably OOM-kills the subprocess
on this machine (96GB RAM) once it reaches the per-chromosome join/write
phase - the whole batch's genome-wide data sits in memory at once, and a
killed process leaves partial per-chromosome output (e.g. chrom=1 written,
chrom=2+ missing) with NO error/traceback, just silent termination. 50
proteins/batch is confirmed to complete successfully. Default here is 25 for
a comfortable safety margin over a run long enough that memory fragmentation
across many batches is also a consideration.

Safety measures (added after a run silently produced incomplete data - see
docs/gscan_coloc_mr_pipeline.md gotcha #8's sibling issue):
  - a lock file so only one driver instance ever runs at a time
  - the child subprocess runs in its own process group and is explicitly
    killed on SIGTERM/SIGINT to the driver, so `kill <driver_pid>` actually
    stops everything instead of leaving an orphaned subprocess running
  - a failed batch (both attempts) has ALL its partial per-chromosome output
    deleted before being recorded as failed, so a silently-incomplete
    protein (some chromosomes present, others missing) never lingers on disk

Usage:
    python3 scripts/build_full_database.py                  # process everything remaining
    python3 scripts/build_full_database.py --batch-size 50  # larger batches (50 confirmed safe, 75 is not)
    python3 scripts/build_full_database.py --limit 100      # stop after N proteins (testing)
"""
import argparse
import json
import os
import re
import signal
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import duckdb

ROOT = Path("/Volumes/Elements/protein_PPP")
STATE_PATH = ROOT / "db" / "etl_state.json"
LOCK_PATH = ROOT / "db" / "etl_driver.lock"
LOG_DIR = ROOT / "db" / "etl_logs"
CATALOG_PATH = "/Users/josh/.ukbppp/catalog.duckdb"
OID_RE = re.compile(r"(OID\d+)")

_child_proc = None  # set while a batch subprocess is running, for signal handling


def _handle_signal(signum, frame):
    global _child_proc
    print(f"\nDriver received signal {signum}, stopping.")
    if _child_proc is not None and _child_proc.poll() is None:
        try:
            os.killpg(os.getpgid(_child_proc.pid), signal.SIGKILL)
            print(f"  killed child process group {_child_proc.pid}")
        except ProcessLookupError:
            pass
    sys.exit(1)


def acquire_lock():
    if LOCK_PATH.exists():
        old_pid = int(LOCK_PATH.read_text().strip())
        try:
            os.kill(old_pid, 0)  # check if alive, doesn't actually signal
            sys.exit(f"Another driver instance appears to be running (pid {old_pid}, lock: {LOCK_PATH}). "
                      f"If you're sure it's dead, remove the lock file and retry.")
        except ProcessLookupError:
            print(f"Stale lock (pid {old_pid} not running) - removing and continuing.")
    LOCK_PATH.write_text(str(os.getpid()))


def release_lock():
    LOCK_PATH.unlink(missing_ok=True)


def load_state() -> dict:
    if STATE_PATH.exists():
        return json.loads(STATE_PATH.read_text())
    return {"completed_batches": [], "failed_batches": [], "started_at": None}


def save_state(state: dict):
    STATE_PATH.write_text(json.dumps(state, indent=2))


def next_batch_id(existing_ids: set[str]) -> int:
    nums = [int(b) for b in existing_ids if b.isdigit()]
    return (max(nums) + 1) if nums else 1


def clean_partial_batch_output(batch_id: str):
    """Delete every file this batch id may have written, in any chromosome,
    in both assoc and sig_hits - used after a batch is given up on, so a
    partially-written (some chromosomes present, others missing) batch never
    lingers looking like real data."""
    removed = 0
    for base in (ROOT / "db" / "assoc", ROOT / "db" / "sig_hits"):
        for f in base.glob(f"chrom=*/batch_{batch_id}.parquet"):
            f.unlink()
            removed += 1
        for f in base.glob(f"chrom=*/._batch_{batch_id}.parquet"):
            f.unlink()
    if removed:
        print(f"  cleaned up {removed} partial chromosome file(s) from failed batch {batch_id}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--batch-size", type=int, default=25)
    ap.add_argument("--limit", type=int, default=None, help="stop after processing this many proteins total")
    args = ap.parse_args()

    signal.signal(signal.SIGTERM, _handle_signal)
    signal.signal(signal.SIGINT, _handle_signal)
    acquire_lock()

    try:
        LOG_DIR.mkdir(parents=True, exist_ok=True)
        state = load_state()
        if state["started_at"] is None:
            state["started_at"] = datetime.now(timezone.utc).isoformat()
            save_state(state)

        con = duckdb.connect(CATALOG_PATH, read_only=True)
        loaded_oids = set()
        # sig_hits mirrors assoc's protein_id set (both written together per
        # batch) but is ~1000x smaller once the database is large, so this
        # scan stays fast instead of a full multi-hundred-GB `assoc` scan.
        for pid in con.sql("SELECT DISTINCT protein_id FROM sig_hits").df()["protein_id"]:
            m = re.search(r"(OID\d+)", pid)
            if m:
                loaded_oids.add(m.group(1))
        con.close()
        print(f"{len(loaded_oids)} proteins already loaded in `assoc`")

        all_tars = sorted(ROOT.glob("*.tar"))
        remaining = [t for t in all_tars if (m := OID_RE.search(t.stem)) and m.group(1) not in loaded_oids]
        if args.limit:
            remaining = remaining[: args.limit]
        print(f"{len(all_tars)} total tars, {len(remaining)} remaining to load")

        if not remaining:
            print("Nothing to do - all proteins loaded.")
            return

        existing_ids = {p.name.split("batch_")[1].split(".")[0]
                         for p in (ROOT / "db" / "assoc" / "chrom=1").glob("batch_*.parquet")
                         if not p.name.startswith("._")}
        bid_counter = next_batch_id(existing_ids)

        chunks = [remaining[i:i + args.batch_size] for i in range(0, len(remaining), args.batch_size)]
        print(f"{len(chunks)} batches of up to {args.batch_size} proteins each, "
              f"starting at batch id {bid_counter:04d}\n")

        total_done = 0
        t_start = time.time()

        for chunk in chunks:
            global _child_proc
            batch_id = f"{bid_counter:04d}"
            bid_counter += 1

            log_path = LOG_DIR / f"batch_{batch_id}.log"
            cmd = [sys.executable, "scripts/build_assoc_batch.py", "--batch-id", batch_id] + [str(t) for t in chunk]

            ok = False
            for attempt in (1, 2):
                t0 = time.time()
                with open(log_path, "w") as logf:
                    _child_proc = subprocess.Popen(cmd, cwd=ROOT, stdout=logf, stderr=subprocess.STDOUT,
                                                    start_new_session=True)
                    returncode = _child_proc.wait()
                _child_proc = None
                elapsed = time.time() - t0
                if returncode == 0:
                    ok = True
                    break
                print(f"  batch {batch_id} attempt {attempt} FAILED (exit {returncode}, "
                      f"{elapsed:.0f}s) - see {log_path}")
                clean_partial_batch_output(batch_id)
                time.sleep(10)

            total_done += len(chunk) if ok else 0
            elapsed_total = time.time() - t_start
            rate = total_done / elapsed_total if elapsed_total > 0 else 0
            eta_h = (len(remaining) - total_done) / rate / 3600 if rate > 0 else float("nan")

            record = {"batch_id": batch_id, "n_proteins": len(chunk),
                      "proteins": [t.stem for t in chunk], "ok": ok,
                      "finished_at": datetime.now(timezone.utc).isoformat()}
            if ok:
                state["completed_batches"].append(record)
                print(f"batch {batch_id}: {len(chunk)} proteins OK "
                      f"[{total_done}/{len(remaining)} done, ~{eta_h:.1f}h remaining]")
            else:
                clean_partial_batch_output(batch_id)
                state["failed_batches"].append(record)
                print(f"batch {batch_id}: FAILED after 2 attempts, cleaned up, moving on - see {log_path}")
            save_state(state)

        print(f"\nDone. {total_done}/{len(remaining)} proteins loaded this run "
              f"({len(state['failed_batches'])} batches failed - check db/etl_logs/).")
    finally:
        release_lock()


if __name__ == "__main__":
    main()
