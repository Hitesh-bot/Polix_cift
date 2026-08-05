# polix/polix_trigger.py

import os
import sys
import time
import argparse
import logging

import yaml

# =================================================
# ADD CIFT ROOT
# =================================================

BASE_DIR = os.path.abspath(
    os.path.join(
        os.path.dirname(__file__),
        ".."
    )
)

sys.path.append(BASE_DIR)

# =================================================
# IMPORTS
# =================================================

from Algorithms.Nsigma import Nsigma
from Algorithms.TopN import TopN
from Algorithms.Cumsum import Cumsum

from EventHandler import EventHandler

from polix.POLIXOrbit import POLIXOrbit

# Nsigma, TopN and Cumsum above are CIFT's own classes, used as
# they stand. Cumsum needs a numeric orbit identifier, which
# POLIXOrbit supplies; see the ORBIT IDENTIFIER note there.
#
# SumThreshold is the one algorithm that needs a POLIX flavour:
# its MAD threshold must be estimated over live bins, or the
# long data gaps of a POLIX pointing turn it into a silent
# no-op. Same class name, event-id prefix and plots.
from polix.POLIXSumThreshold import SumThreshold

# =================================================
# LOGGER
# =================================================

def setup_logger():

    logger = logging.getLogger("POLIX")

    logger.setLevel(logging.INFO)

    if not logger.handlers:

        ch = logging.StreamHandler()

        logger.addHandler(ch)

    return logger

# =================================================
# MAIN
# =================================================

def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(

        "--file",

        default=None,

        help="POLIX event FITS file. Absolute, or a name looked up in "
             "polix_data_dir. Defaults to polix_event_file in config.yaml."

    )

    parser.add_argument(

        "--mkf",

        default=None,

        help=(
            "POLIX HK/mkf file. Absolute, or a name looked up in "
            "polix_data_dir. Defaults to polix_mkf_file in "
            "config.yaml. Supplies the FE*_SAA and FE*_HV_STAT "
            "flags used to split the pointing into good windows, "
            "exactly as CIFT splits a CZTI orbit on SAA. Without "
            "it the pipeline falls back to inferring dead time "
            "from photon gaps, which misses the SAA entry/exit "
            "ramps."
        )

    )

    args = parser.parse_args()

    logger = setup_logger()

    # =================================================
    # CONFIG
    # =================================================
    #
    # Every POLIX parameter now lives in the shared CIFT config.yaml,
    # under keys prefixed polix_. Nothing there is visible to CZTI or
    # Veto, whose classes read czt_* / veto_* and the unprefixed keys,
    # so adding the POLIX block cannot affect them.
    #
    # CIFT's own classes (Lightcurve, Nsigma, TopN, Cumsum) expect
    # UNPREFIXED names -- filterwidth, Nsigma-N and so on. The POLIX
    # values deliberately differ from the CZTI ones for filterorder and
    # the bad-detector cuts, so they are stored prefixed and mapped onto
    # the generic names here. That way the two instruments cannot
    # overwrite each other's tuning in the shared file.
    # =================================================

    config_file = os.path.join(BASE_DIR, "config.yaml")

    with open(config_file, "r") as f:
        yml = yaml.safe_load(f)

    config = {

        # ---- names CIFT's own classes read (unprefixed) ----
        "filtertype":            yml["polix_filtertype"],
        "filterorder":           yml["polix_filterorder"],
        "filterwidth":           yml["polix_filterwidth"],
        "bad_quad_frac_cutoff":  yml["polix_bad_quad_frac_cutoff"],
        "bad_quad_dip_cutoff":   yml["polix_bad_quad_dip_cutoff"],
        "Nsigma-N":              yml["polix_Nsigma_N"],
        "TopN-N":                yml["polix_TopN_N"],
        "Cumsum-far":            yml["polix_Cumsum_far"],
        "Cumsum-timespan":       yml["polix_Cumsum_timespan"],
        "Cumsum-orbit-window":   yml["polix_Cumsum_orbit_window"],
        "db":                    yml["polix_db"],

        # ---- names POLIXOrbit reads (shared with CIFT) ----
        "SAA_buffer_time":       yml["polix_SAA_buffer_time"],
        "split_min_time":        yml["polix_split_min_time"],
        "superevent_group_time": yml["polix_superevent_group_time"],

        # ---- candidate filter, read below ----
        "superevent_min_events": yml["polix_superevent_min_events"],
        "superevent_min_coinc":  yml["polix_superevent_min_coinc"],
    }

    # POLIXDetector and POLIXOrbit read the polix_* keys directly
    # (time bins, energy bands, cutoff, PHA anchors, result dir, min gap),
    # so pass the whole prefixed block through untouched.
    config.update(
        {k: v for k, v in yml.items() if k.startswith("polix_")}
    )

    # -------------------------------------------------
    # RESOLVE PATHS
    #
    # Everything becomes absolute here, so the pipeline can be launched
    # from any working directory and moving to another machine means
    # editing polix_data_dir / polix_output_dir and nothing else.
    # -------------------------------------------------

    data_dir = os.path.abspath(yml["polix_data_dir"])
    out_dir = os.path.abspath(yml["polix_output_dir"])

    def under(root, path):
        return path if os.path.isabs(path) else os.path.join(root, path)

    event_file = under(data_dir, args.file or yml["polix_event_file"])
    mkf_file = args.mkf or yml.get("polix_mkf_file")
    if mkf_file:
        mkf_file = under(data_dir, mkf_file)

    os.makedirs(out_dir, exist_ok=True)

    config["polix_result_dir"] = under(out_dir, yml["polix_result_dir"])
    config["db"] = under(out_dir, yml["polix_db"])

    for label, path in [("event file", event_file), ("mkf file", mkf_file)]:
        if path and not os.path.exists(path):
            raise SystemExit(
                f"\n{label} not found: {path}\n"
                f"Check polix_data_dir in {config_file}, or pass an "
                f"absolute path on the command line.\n"
            )

    print(f"\nConfig       : {config_file}")
    print(f"Data dir     : {data_dir}")
    print(f"Output dir   : {out_dir}")
    print(f"Event file   : {os.path.basename(event_file)}")
    print(f"HK file      : {os.path.basename(mkf_file) if mkf_file else '(none)'}")
    print(f"Timescales   : {yml['polix_time_bins']}")
    print(f"Energy bands : {yml['polix_energy_bands']}")
    print(f"Coincidence  : {yml['polix_cutoff']} of 5 light curves")


    AVAILABLE = {
        "Nsigma": Nsigma,
        "TopN": TopN,
        "SumThreshold": SumThreshold,
        "Cumsum": Cumsum,
    }

    requested = yml.get("polix_algorithms", list(AVAILABLE))

    unknown = [a for a in requested if a not in AVAILABLE]

    if unknown:
        raise SystemExit(
            f"\nUnknown algorithm(s) in polix_algorithms: {unknown}\n"
            f"Valid names: {list(AVAILABLE)}\n"
        )

    if not requested:
        raise SystemExit("\npolix_algorithms is empty -- nothing to run.\n")

    # create_superevents inherits CIFT's rule that a candidate made up
    # ENTIRELY of Top-N detections is discarded, because that algorithm
    # flags the N brightest bins whether or not anything is there. Running
    # Top-N alone therefore yields zero candidates by construction.
    if requested == ["TopN"]:
        print(
            "\nWARNING: Top-N is the only algorithm selected. Candidates "
            "composed entirely of Top-N detections are rejected by "
            "create_superevents (CIFT's rule), so this run will produce "
            "no candidates.\n"
        )

    print(f"Algorithms   : {', '.join(requested)}")

    # =================================================
    # LOAD ORBIT
    # =================================================

    print("\nLoading POLIX data...")

    orbit = POLIXOrbit(

        fits_file=event_file,

        mkf_file=mkf_file,

        config=config

    )

    print(

        f"Orbit loaded "
        f"({orbit.starttime:.2f} → {orbit.endtime:.2f})"

    )

    # =================================================
    # DETREND LIGHTCURVES
    # =================================================

    print("\nDetrending lightcurves...")

    orbit.detrend_lcs()

    # =================================================
    # RUN ALGORITHMS
    # =================================================
    #
    # Which algorithms run is set by polix_algorithms in config.yaml.
    # CIFT itself has no equivalent -- OrbitHandler.py hardcodes
    #     algorithms = [Cumsum, Nsigma, TopN, SumThreshold]
    # -- so this is a POLIX addition, not a ported feature. It is
    # confined to this driver; no CIFT code is involved.
    #
    # SumThreshold resolves to the POLIX subclass imported above; the
    # other three are CIFT's own classes.
    # =================================================

    algorithms = [
        AVAILABLE[name](config=config, logger=logger)
        for name in requested
    ]

    for algo in algorithms:

        print(
            f"\nRunning {algo.__class__.__name__}..."
        )

        logger.info(
            f"\nRunning algorithm: {algo.id}\n"
        )

        before = len(orbit.events)

        t_ref = time.time()

        algo.run(

            orbit,

            plot=yml.get("polix_algo_plot", True)

        )

        print(

            f"  {algo.__class__.__name__} ({algo.id}): "
            f"{len(orbit.events) - before} events "
            f"in {time.time() - t_ref:.1f} s"

        )

    # =================================================
    # PER-ALGORITHM EVENT SUMMARY
    # =================================================

    print("\n===== RAW EVENTS =====\n")

    counts = {}

    for event in orbit.events:

        counts[event[0][:2]] = counts.get(
            event[0][:2], 0
        ) + 1

    for algo_id, n in sorted(counts.items()):

        print(f"  {algo_id} : {n}")

    print(f"  TOTAL : {len(orbit.events)}")

    # =================================================
    # CONVERT EVENTS -> DICT FORMAT
    # =================================================

    converted_events = []

    for ev in orbit.events:

        converted_events.append({

            # keys mirror CIFT's {detector}_events column names, and the
            # positions are those of Algorithm.create_event:
            #   [eventid, triggertime, orbit, tbin, total_significance,
            #    band_significances, det_quads, bad_quads, peak_maps]
            "eventid": ev[0],

            "triggertime": ev[1],

            "orbit": ev[2],

            "time_bin": ev[3],

            "timescale": ev[3],

            "total_significance": ev[4],

            "band_significances": ev[5],

            "det_quads": ev[6],

            "bad_quads": ev[7],

            "peak_maps": ev[8]

        })

    orbit.events = converted_events

    # =================================================
    # CREATE SUPEREVENTS
    # =================================================

    print("\nCreating superevents...")

    orbit.create_superevents()

    print(

        f"\nCreated "
        f"{len(orbit.super_events)} "
        f"superevents"

    )

    # =================================================
    # FILTER WEAK SUPEREVENTS
    # =================================================
    #
    # SUPEREVENT FORMAT:
    #
    # [0] super_eventid
    # [1] triggertime
    # [2] n_events
    # [3] detector
    # [4] fits_file
    # [5] triggertime_str
    # [6] coincidence
    #
    # =================================================
    #
    # FILTER CONDITIONS:
    #
    #   n_events   >= superevent_min_events
    #   coincidence >= superevent_min_coinc
    #
    # =================================================
    #
    # REASON:
    #
    # Long uninterrupted POLIX orbits +
    # SumThreshold generate a very large
    # number of weak/noisy superevents.
    #
    # Processing ALL superevents through:
    #
    #   - LC generation
    #   - spectrogram generation
    #   - T90 calculation
    #   - plotting
    #
    # causes very large runtime and memory
    # usage and can eventually lead to
    # Linux OOM termination.
    #
    # Therefore we keep only stronger
    # clustered candidates before
    # EventHandler processing.
    #
    # NOTE ON THE THRESHOLD:
    #
    # This used to be a hardcoded n_events >= 10.
    # That number was tuned in a regime where
    #
    #   - POLIXOrbit had num_splits = 4 with aliased
    #     Lightcurve objects, so every detection was
    #     written 4 times, and
    #   - the ~17% of the pointing with no data was
    #     not masked, so SumThreshold's MAD threshold
    #     was far too low
    #
    # which together produced ~6000 events and ~100
    # superevents per pointing. Both causes are fixed
    # (see POLIXOrbit.bin_and_store_data and
    # POLIXOrbit.build_lightcurve), the event count is
    # down to ~90, and there is no longer any OOM
    # pressure to protect against. Keeping n_events >= 10
    # -- or even >= 3 -- would now throw away almost
    # every real candidate.
    #
    # =================================================

    min_events = config["superevent_min_events"]

    min_coinc = config["superevent_min_coinc"]

    filtered_superevents = []

    for se in orbit.super_events:

        try:

            n_events = int(se[2])

            coincidence = int(se[6])

            if (
                n_events >= min_events
                and
                coincidence >= min_coinc
            ):

                filtered_superevents.append(se)

        except Exception as e:

            print(
                f"\nFiltering error: {e}"
            )

    # =================================================
    # PRINT FILTER STATS
    # =================================================

    print(

        "\nFiltering superevents : "

        f"{len(orbit.super_events)} "

        f"-> {len(filtered_superevents)}"

    )

    # =================================================
    # UPDATE SUPEREVENT LIST
    # =================================================

    orbit.super_events = filtered_superevents

    # =================================================
    # STORE EVENTS IN DATABASE
    # =================================================

    print("\nStoring events in database...")

    orbit.store_in_table()

    # =================================================
    # RUN EVENT HANDLER
    # =================================================

    print("\nRunning EventHandler...")

    try:

        handler = EventHandler(

            orbit=orbit

        )

        handler.process()

    except Exception as e:

        import traceback

        print(
            f"\nEventHandler failed: {e}"
        )

        traceback.print_exc()

    # =================================================
    # FINISHED
    # =================================================

    print("\nPipeline completed.")

# =================================================
# ENTRY
# =================================================

if __name__ == "__main__":

    main()