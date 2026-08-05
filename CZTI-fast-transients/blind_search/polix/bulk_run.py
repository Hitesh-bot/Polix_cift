# polix/bulk_run.py

"""
Run the POLIX blind search over many observations.

The POLIX counterpart of CIFT's bulk_run.py: discover the observations in
polix_data_dir, pair each event file with its housekeeping file, and process
them across a pool of worker processes.

Observations are independent, so this is embarrassingly parallel. Each
observation is run in its own subprocess by invoking polix_trigger.py, which
keeps the workers isolated from one another -- no shared interpreter state,
and a crash in one observation cannot bring down the run.

RESUMABLE
---------

Every processed observation writes a row to the `orbits` table recording its
data path, good windows and search settings. bulk_run reads that table and
skips observations already present, so a run interrupted after 120 of 180
observations resumes where it stopped. Pass --reprocess to override.

The database accumulates: tables are created IF NOT EXISTS and rows inserted
with INSERT OR IGNORE, so re-processing an observation is idempotent rather
than destructive.

OUTPUT LAYOUT
-------------

polix_result_dir in config.yaml should contain the {orbit} placeholder, so
each observation gets its own product tree. Algorithm.run names its plots
without the observation in the filename, so a shared directory would mean
each observation silently overwriting the previous one's plots.

USAGE
-----
    # see what would be processed, without running anything
    python bulk_run.py --dry-run

    # process everything on 8 cores
    python bulk_run.py --ncores 8

    # try two observations first
    python bulk_run.py --ncores 2 --limit 2

Storage is dominated by the per-algorithm diagnostic PDFs. For a first pass
over a large archive, consider setting polix_algo_plot: false in config.yaml
and regenerating plots only for candidates worth inspecting.
"""

import os
import re
import sys
import glob
import time
import sqlite3
import argparse
import subprocess
import multiprocessing as mp

import yaml

BASE_DIR = os.path.abspath(
    os.path.join(os.path.dirname(__file__), "..")
)

TRIGGER = os.path.join(BASE_DIR, "polix", "polix_trigger.py")

CONFIG = os.path.join(BASE_DIR, "config.yaml")


# =====================================================
# DISCOVERY
# =====================================================

def find_observations(data_dir, event_glob, mkf_glob):
    """
    Pair each POLIX event file with its housekeeping file.

    The two share an observation stem, e.g.

        GaincorrUTeventsX01_PLX_P01_0004_000002.fits
                         ^^^^^^^^^^^^^^^^^^^^^^^
        X01_PLX_P01_0004_000002_HK_L0_V1p1.mkf

    so the stem is recovered from the event filename and used to locate the
    housekeeping file.

    Args:
        data_dir (str): directory holding both kinds of file
        event_glob (str): pattern matching event files
        mkf_glob (str): pattern for the housekeeping file; "{stem}" is
            substituted with the observation stem

    Returns:
        tuple[list, list]: (event, mkf) pairs, and event files with no
        housekeeping file found.
    """

    events = sorted(glob.glob(os.path.join(data_dir, event_glob)))

    paired, orphans = [], []

    for ev in events:

        name = os.path.basename(ev)

        # strip any leading product-name prefix and the extension
        stem = re.sub(r"^[A-Za-z]*?(?=X\d)", "", name)
        stem = os.path.splitext(stem)[0]

        hits = glob.glob(os.path.join(data_dir, mkf_glob.format(stem=stem)))

        if hits:
            paired.append((ev, sorted(hits)[0]))
        else:
            orphans.append(ev)

    return paired, orphans


def already_done(db_path):
    """Data paths of observations already recorded in the orbits table."""

    if not os.path.exists(db_path):
        return set()

    con = sqlite3.connect(db_path, timeout=30)

    try:
        rows = con.execute("SELECT data_path FROM orbits").fetchall()
    except sqlite3.OperationalError:
        return set()          # table not created yet
    finally:
        con.close()

    # realpath both sides, so a symlink to an already-processed file is
    # recognised rather than reprocessed
    return {os.path.realpath(r[0]) for r in rows if r[0]}


# =====================================================
# ONE OBSERVATION
# =====================================================

def run_one(job):
    """
    Process a single observation in a subprocess.

    Returns:
        dict: outcome record for the summary table.
    """

    idx, total, event_file, mkf_file = job

    t0 = time.time()

    proc = subprocess.run(
        [sys.executable, TRIGGER, "--file", event_file, "--mkf", mkf_file],
        capture_output=True, text=True
    )

    out = proc.stdout

    def grab(pattern, cast=int, default=None):
        m = re.search(pattern, out)
        return cast(m.group(1)) if m else default

    rec = {
        "event_file": os.path.basename(event_file),
        "ok": proc.returncode == 0 and "Pipeline completed" in out,
        "events": grab(r"TOTAL\s*:\s*(\d+)"),
        "candidates": grab(r"Created (\d+) superevents"),
        "windows": grab(r"Splits: (\d+) good windows"),
        "minutes": (time.time() - t0) / 60.0,
    }

    if not rec["ok"]:
        tail = (proc.stderr or out).strip().split("\n")[-1:]
        rec["error"] = tail[0][:160] if tail else "unknown failure"

    status = "ok  " if rec["ok"] else "FAIL"
    print(f"  [{idx:>3}/{total}] {status} {rec['event_file'][:44]:<46}"
          f"{rec['minutes']:5.1f} min"
          + (f"  {rec['events']} ev -> {rec['candidates']} cand"
             if rec["ok"] else f"  {rec.get('error','')}"),
          flush=True)

    return rec


# =====================================================
# MAIN
# =====================================================

def main():

    parser = argparse.ArgumentParser()
    parser.add_argument("--ncores", type=int, default=4,
                        help="parallel worker processes (default 4)")
    parser.add_argument("--data-dir", default=None,
                        help="override polix_data_dir from config.yaml")
    parser.add_argument("--limit", type=int, default=None,
                        help="process at most this many observations")
    parser.add_argument("--reprocess", action="store_true",
                        help="also run observations already in the orbits table")
    parser.add_argument("--dry-run", action="store_true",
                        help="list what would be processed, then stop")
    args = parser.parse_args()

    with open(CONFIG) as f:
        yml = yaml.safe_load(f)

    data_dir = os.path.abspath(args.data_dir or yml["polix_data_dir"])
    out_dir = os.path.abspath(yml["polix_output_dir"])

    db = yml["polix_db"]
    db = db if os.path.isabs(db) else os.path.join(out_dir, db)

    event_glob = yml.get("polix_event_glob", "GaincorrUTevents*.fits")
    mkf_glob = yml.get("polix_mkf_glob", "{stem}*.mkf")

    print(f"\nConfig     : {CONFIG}")
    print(f"Data dir   : {data_dir}")
    print(f"Output dir : {out_dir}")
    print(f"Database   : {db}")

    if "{orbit}" not in str(yml.get("polix_result_dir", "")):
        print("\nWARNING: polix_result_dir has no {orbit} placeholder, so every\n"
              "         observation will write into the same directory and\n"
              "         overwrite the previous one's algorithm plots.\n")

    paired, orphans = find_observations(data_dir, event_glob, mkf_glob)

    print(f"\nFound      : {len(paired)} observations with housekeeping")

    if orphans:
        print(f"             {len(orphans)} event files with no mkf, skipped:")
        for o in orphans[:5]:
            print(f"               {os.path.basename(o)}")
        if len(orphans) > 5:
            print(f"               ... and {len(orphans)-5} more")

    done = set() if args.reprocess else already_done(db)

    todo = [p for p in paired if os.path.realpath(p[0]) not in done]

    if done:
        print(f"Already run: {len(paired) - len(todo)} (skipped; --reprocess to force)")

    if args.limit:
        todo = todo[:args.limit]

    print(f"To process : {len(todo)}")

    if not todo:
        print("\nNothing to do.\n")
        return 0

    if args.dry_run:
        print("\n--dry-run, so stopping here. Would process:\n")
        for ev, mk in todo:
            print(f"   {os.path.basename(ev):<48} + {os.path.basename(mk)}")
        print()
        return 0

    jobs = [(i + 1, len(todo), ev, mk) for i, (ev, mk) in enumerate(todo)]

    print(f"\nRunning on {args.ncores} cores"
          f"  (~{len(todo) * 12 / args.ncores / 60:.1f} h at 12 min each)\n")

    t0 = time.time()

    if args.ncores == 1:
        results = [run_one(j) for j in jobs]
    else:
        ctx = mp.get_context("spawn")
        with ctx.Pool(args.ncores) as pool:
            results = pool.map(run_one, jobs)

    # =================================================
    # SUMMARY
    # =================================================

    ok = [r for r in results if r["ok"]]
    bad = [r for r in results if not r["ok"]]

    print("\n" + "=" * 66)
    print(f"  {len(ok)} succeeded, {len(bad)} failed,"
          f" in {(time.time()-t0)/60:.1f} min")
    print("=" * 66)

    if ok:
        ev = sum(r["events"] or 0 for r in ok)
        ca = sum(r["candidates"] or 0 for r in ok)
        print(f"  events     : {ev:,}")
        print(f"  candidates : {ca:,}"
              f"   ({ca/len(ok):.1f} per observation)")
        print(f"  mean time  : {sum(r['minutes'] for r in ok)/len(ok):.1f} min")

    if bad:
        print("\n  failures:")
        for r in bad:
            print(f"    {r['event_file']}: {r.get('error','')}")

    print(f"\n  archive: {db}")
    print("  query it with e.g.")
    print("    SELECT COUNT(*) FROM orbits;")
    print("    SELECT super_eventid, num_events, czt_t90 FROM superevents"
          " ORDER BY num_events DESC LIMIT 20;\n")

    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
