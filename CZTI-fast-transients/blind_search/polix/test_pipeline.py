# polix/test_pipeline.py

"""
Smoke tests for the POLIX blind-search pipeline.

Checks the parts that have broken before, in the order the pipeline
runs them, and prints PASS/FAIL per check. Exits non-zero if anything
fails, so it can be used in a script.

Usage
-----
    # fast: one timescale only, ~1 min
    python test_pipeline.py --file <events.fits> --mkf <hk.mkf> --quick

    # full: every timescale, no EventHandler, ~3 min
    python test_pipeline.py --file <events.fits> --mkf <hk.mkf>

    # also check a database produced by a previous full run
    python test_pipeline.py --file ... --mkf ... --db polix.db

This does NOT run EventHandler (spectrograms and T90); for that, run
polix_trigger.py itself.
"""

import os
import sys
import argparse
import logging
import sqlite3

BASE_DIR = os.path.abspath(
    os.path.join(os.path.dirname(__file__), "..")
)

sys.path.append(BASE_DIR)

import numpy as np

from Algorithms.Nsigma import Nsigma
from Algorithms.TopN import TopN
from Algorithms.Cumsum import Cumsum
from polix.POLIXSumThreshold import SumThreshold

from polix.POLIXOrbit import POLIXOrbit
from polix.POLIXDetector import POLIX


RESULTS = []


def check(name, condition, detail=""):
    """Record and print the outcome of one check."""

    RESULTS.append((name, bool(condition)))

    status = "PASS" if condition else "FAIL"

    print(f"  [{status}] {name}" + (f"  --  {detail}" if detail else ""))

    return bool(condition)


def main():

    parser = argparse.ArgumentParser()
    parser.add_argument("--file", required=True, help="POLIX event FITS file")
    parser.add_argument("--mkf", default=None, help="POLIX HK/mkf file")
    parser.add_argument("--quick", action="store_true",
                        help="test a single timescale only")
    parser.add_argument("--db", default=None,
                        help="also validate this database from a previous run")
    args = parser.parse_args()

    logging.basicConfig(level=logging.ERROR)
    logger = logging.getLogger("POLIX")

    config = {
        "filtertype": "median",
        "filterorder": 3,
        "filterwidth": 100,
        "bad_quad_frac_cutoff": 0.5,
        "bad_quad_dip_cutoff": 5,
        "Nsigma-N": 5,
        "TopN-N": 5,
        "db": "test_polix.db",
        "Cumsum-far": 1.0,
        "Cumsum-timespan": 4156.0,
        "Cumsum-orbit-window": 5,
        "SAA_buffer_time": 100.0,
        "split_min_time": 100.0,
        "superevent_group_time": 5,
        "superevent_min_events": 1,
        "superevent_min_coinc": 2,
    }

    # Start from a clean witness table so the Cumsum check is meaningful
    if os.path.exists(config["db"]):
        os.remove(config["db"])

    # =================================================
    print("\n1. DETECTOR CONFIGURATION")
    # =================================================

    det = POLIX()

    expected_bins = [0.064, 0.256, 1.024, 4.096, 16.384]

    check("time bins match CIFT czt_time_bins",
          det.time_bins == expected_bins, f"{det.time_bins}")

    check("five light curves per time bin (A-D + S)",
          len(det.quadnames) == 5, f"{det.quadnames}")

    check("coincidence cutoff is 2 of 5",
          det.cutoff == 2, f"cutoff={det.cutoff}")

    if args.quick:
        det_bins = [1.024]
        POLIX.__init__.__globals__  # keep linters quiet
        print("     (--quick: restricting to 1.024 s for the rest of the run)")
    else:
        det_bins = expected_bins

    # =================================================
    print("\n2. ORBIT CONSTRUCTION")
    # =================================================

    # Restrict time bins before the orbit bins the data
    original_bins = POLIX.time_bins if hasattr(POLIX, "time_bins") else None
    orbit = POLIXOrbit.__new__(POLIXOrbit)
    _patch = POLIX()
    _patch.time_bins = det_bins

    # Build the orbit with the (possibly reduced) time-bin list
    import polix.POLIXOrbit as POM
    _real_polix = POM.POLIX

    class _PatchedPOLIX(_real_polix):
        def __init__(self, config=None):
            super().__init__(config)
            self.time_bins = det_bins

    POM.POLIX = _PatchedPOLIX
    try:
        orbit = POLIXOrbit(args.file, config, mkf_file=args.mkf)
    finally:
        POM.POLIX = _real_polix

    check("orbit id is numeric (Cumsum needs int(orbit))",
          orbit.orbit.isdigit(), f"orbit={orbit.orbit!r}")

    check("orbit id is unpadded, as Cumsum's SQL bounds assume",
          orbit.orbit == str(int(orbit.orbit)), f"orbit={orbit.orbit!r}")

    if args.mkf:
        check("SAA intervals found in housekeeping",
              len(orbit.saa_start) > 0,
              f"{len(orbit.saa_start)} intervals")

    check("at least one good window",
          orbit.num_splits >= 1, f"{orbit.num_splits} splits")

    check("splits do not overlap and are ordered",
          all(orbit.split_end[i] <= orbit.split_start[i + 1]
              for i in range(orbit.num_splits - 1)))

    good = sum(e - s for s, e in zip(orbit.split_start, orbit.split_end))
    span = orbit.endtime - orbit.starttime

    check("good time is a sensible fraction of the pointing",
          0.3 < good / span < 1.0, f"{100 * good / span:.1f}% of {span:.0f} s")

    check("lc structure is lc[det][split][(tbin, ebin)]",
          len(orbit.lc) == len(orbit.dets)
          and len(orbit.lc[0]) == orbit.num_splits)

    # =================================================
    print("\n3. LIGHT CURVES AND DETRENDING")
    # =================================================

    orbit.detrend_lcs()

    lc = orbit.lc[0][0][(det_bins[0], 0)]

    check("five quadrant light curves present",
          lc.num_quads == 5, f"num_quads={lc.num_quads}")

    check("detrending window is 100 s",
          abs(lc.filterbins * lc.tbin - 100) < 2 * lc.tbin,
          f"{lc.filterbins} bins x {lc.tbin} s")

    finite = np.isfinite(lc.detrended)

    check("no light curve is entirely NaN",
          all(finite[q].any() for q in range(lc.num_quads)))

    check("every NaN bin is masked (SumThreshold relies on this)",
          bool(lc.mask[~finite].all()) if (~finite).any() else True)

    check("masked fraction is plausible",
          lc.mask.mean() < 0.6, f"{100 * lc.mask.mean():.1f}% masked")

    # =================================================
    print("\n4. ALGORITHMS")
    # =================================================

    algos = [
        ("Nsigma", Nsigma(config, logger), "EN"),
        ("TopN", TopN(config, logger), "ET"),
        ("SumThreshold", SumThreshold(config, logger), "ES"),
        ("Cumsum", Cumsum(config, logger), "EC"),
    ]

    for name, algo, expected_id in algos:

        check(f"{name}: event-id prefix is {expected_id}",
              algo.id == expected_id, f"id={algo.id}")

        check(f"{name}: class name preserved (plot directory)",
              algo.__class__.__name__ == name,
              f"{algo.__class__.__name__}")

        peak_map, meta = algo.find_peaks(lc)

        check(f"{name}: peak map shape is (nquads, nbins)",
              peak_map.shape == (lc.num_quads, lc.length),
              f"{peak_map.shape}")

        check(f"{name}: no flags on masked bins",
              not bool((peak_map & lc.mask).any()))

        # A single quiet window legitimately yields zero flags -- Nsigma
        # at 5 sigma over a few thousand bins is expected to find nothing
        # most of the time. The check that each algorithm actually
        # produces events is made over the whole observation in step 5.
        check(f"{name}: does not flag an implausible fraction",
              peak_map.sum() < 0.5 * peak_map.size,
              f"{peak_map.sum()} of {peak_map.size} bins flagged")

    # -------- SumThreshold's specific failure mode -----
    st = algos[2][1]
    med, mad = st._med_mad(lc.detrended[0], lc.mask[0])

    check("SumThreshold: MAD threshold is finite despite data gaps",
          np.isfinite(med) and np.isfinite(mad) and mad > 0,
          f"med={med:.3f} mad={mad:.3f}")

    # -------- Cumsum witness accumulation --------------
    if orbit.num_splits > 2:

        cs = algos[3][1]
        counts = []

        for split in range(min(4, orbit.num_splits)):
            slc = orbit.lc[0][split][(det_bins[0], 0)]
            counts.append(len(cs.get_neighbour_cutoffs(slc)[0]))
            cs.find_peaks(slc)

        check("Cumsum: witness cutoffs accumulate across good windows",
              counts == sorted(counts) and counts[-1] > counts[0],
              f"witnesses per split: {counts}")

    # =================================================
    print("\n5. EVENT AND SUPEREVENT CONSTRUCTION")
    # =================================================

    for name, algo, _ in algos:
        algo.run(orbit, plot=False)

    check("algorithms produced events", len(orbit.events) > 0,
          f"{len(orbit.events)} events")

    prefixes = {e[0][:2] for e in orbit.events}

    check("all four algorithms contributed",
          prefixes == {"EN", "ET", "ES", "EC"}, f"{sorted(prefixes)}")

    check("every event id encodes the detector",
          all(e[0][2] == orbit.dets[0].id for e in orbit.events))

    orbit.events = [
        {"eventid": e[0], "triggertime": e[1], "orbit": e[2],
         "time_bin": e[3], "timescale": e[3], "total_significance": e[4],
         "band_significances": e[5], "det_quads": e[6], "bad_quads": e[7],
         "peak_maps": e[8]}
        for e in orbit.events
    ]

    orbit.create_superevents()

    check("superevents created", len(orbit.super_events) > 0,
          f"{len(orbit.super_events)} superevents")

    check("every superevent maps to at least one event",
          len(orbit.event_map) >= len(orbit.super_events))

    mapped = {m[0] for m in orbit.event_map}
    ids = {e["eventid"] for e in orbit.events}

    check("no event id in the map is unknown", mapped <= ids)

    check("all trigger times fall inside a good window",
          all(orbit.find_split(se[1]) != -1 for se in orbit.super_events))

    # =================================================
    print("\n6. DATABASE")
    # =================================================

    orbit.store_in_table()

    con = sqlite3.connect(orbit.db)

    tables = {r[0] for r in con.execute(
        "SELECT name FROM sqlite_master WHERE type='table'")}

    check("all pipeline tables present",
          {"polix_events", "superevents", "event_map"} <= tables,
          f"{sorted(tables)}")

    check("orbit and Cumsum share one database",
          orbit.db == config["db"], f"{orbit.db} vs {config['db']}")

    check("cumsum_cutoffs survived store_in_table",
          "cumsum_cutoffs" in tables)

    # Column names must match CIFT's {detector}_events / superevents so a
    # POLIX database can be queried with the same SQL as a CZTI one.
    ev_cols = [r[1] for r in con.execute("PRAGMA table_info(polix_events)")]
    expect_ev = ["eventid", "triggertime", "triggertime_isot", "algorithm",
                 "orbit", "time_bin", "total_significance",
                 "band_significances", "det_quads", "bad_quads", "peak_maps"]
    check("polix_events columns match CIFT's czt_events",
          ev_cols == expect_ev, f"{ev_cols}")

    se_cols = {r[1] for r in con.execute("PRAGMA table_info(superevents)")}
    check("superevents has CIFT's coincidences and link_to_products",
          {"coincidences", "link_to_products"} <= se_cols)

    n_isot = con.execute(
        "SELECT COUNT(*) FROM polix_events WHERE triggertime_isot LIKE '20%'"
    ).fetchone()[0]
    check("triggertime_isot populated with real UTC",
          n_isot == len(orbit.events), f"{n_isot} rows")

    n_alg = con.execute(
        "SELECT COUNT(DISTINCT algorithm) FROM polix_events").fetchone()[0]
    check("algorithm column populated", n_alg == 4, f"{n_alg} distinct")

    n_ev = con.execute("SELECT COUNT(*) FROM polix_events").fetchone()[0]

    check("events written to database", n_ev == len(orbit.events),
          f"{n_ev} rows")

    con.close()

    # =================================================
    if args.db and os.path.exists(args.db):
        print(f"\n7. PREVIOUS RUN: {args.db}")

        con = sqlite3.connect(args.db)

        n = con.execute("SELECT COUNT(*) FROM superevents").fetchone()[0]
        check("superevents table populated", n > 0, f"{n} candidates")

        t90 = con.execute(
            "SELECT COUNT(*) FROM superevents WHERE czt_t90 > 0").fetchone()[0]
        check("T90 measured for some candidates", t90 > 0,
              f"{t90} of {n}")

        saa = con.execute(
            "SELECT COUNT(*) FROM superevents WHERE time_since_saa = 999999.0"
        ).fetchone()[0]
        check("SAA times are real, not placeholders", saa == 0,
              f"{saa} rows still at 999999")

        con.close()

    # =================================================
    passed = sum(1 for _, ok in RESULTS if ok)
    total = len(RESULTS)

    print("\n" + "=" * 60)
    print(f"  {passed} / {total} checks passed")
    print("=" * 60 + "\n")

    if passed != total:
        print("  Failed:")
        for name, ok in RESULTS:
            if not ok:
                print(f"    - {name}")
        print()

    return 0 if passed == total else 1


if __name__ == "__main__":
    sys.exit(main())
