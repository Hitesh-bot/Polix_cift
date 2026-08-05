# polix/polix_trigger.py

import os
import sys
import argparse
import logging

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

from EventHandler import EventHandler

from polix.POLIXOrbit import POLIXOrbit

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

        required=True,

        help="POLIX event FITS file"

    )

    args = parser.parse_args()

    logger = setup_logger()

    # =================================================
    # CONFIG
    # =================================================

    config = {

        # ---------------------------------------------
        # FILTERING
        # ---------------------------------------------

        "filtertype": "median",

        "filterorder": 3,

        "filterwidth": 20,

        # ---------------------------------------------
        # BAD QUAD CUTS
        # ---------------------------------------------

        "bad_quad_frac_cutoff": 0.5,

        "bad_quad_dip_cutoff": 5,

        # ---------------------------------------------
        # NSIGMA
        # ---------------------------------------------

        "Nsigma-N": 5,

        # ---------------------------------------------
        # EVENT HANDLER
        # ---------------------------------------------

        "SAA_buffer_time": 0,

        "blind_candidate": False,

        "spectrogram_time": 100,

        "spectrogram_bins": 256,

        "trigger_time_durations": [

            0.1,
            0.5,
            1.0

        ],

        # ---------------------------------------------
        # T90
        # ---------------------------------------------

        "t90_bin": 0.1,

        "t90_background_order": 1,

        "t90_sigma": 3,

        "t90_search_window": 100,

    }

    # =================================================
    # LOAD ORBIT
    # =================================================

    print("\nLoading POLIX data...")

    orbit = POLIXOrbit(

        fits_file=args.file,

        config=config

    )

    print(

        f"Orbit loaded "
        f"({orbit.starttime:.2f} → {orbit.endtime:.2f})"

    )

    # =================================================
    # DETREND
    # =================================================

    print("\nDetrending lightcurves...")

    orbit.detrend_lcs()

    # =================================================
    # RUN NSIGMA
    # =================================================

    print("\nRunning Nsigma...")

    algo = Nsigma(

        config=config,

        logger=logger

    )

    algo.run(

        orbit,

        plot=True

    )

    # =================================================
    # PRINT RAW EVENTS
    # =================================================

    print("\n===== RAW EVENTS =====\n")

    for event in orbit.events:

        print(event)

    # =================================================
    # CONVERT EVENTS -> DICT FORMAT
    # =================================================

    converted_events = []

    for ev in orbit.events:

        converted_events.append({

            "eventid": ev[0],

            "triggertime": ev[1],

            "detector": ev[2],

            "time_bin": ev[3],

            "timescale": ev[3],

            "snr": ev[4],

            "snr_list": ev[5],

            "quads": ev[6],

            "badquads": ev[7],

            "coincs": ev[8]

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
    # STORE DATABASE
    # =================================================

    print("\nStoring events in database...")

    orbit.store_in_table()

    # =================================================
    # RUN EVENT HANDLER
    # =================================================

    print("\nRunning EventHandler...")

    try:

        # =============================================
        # IMPORTANT FIX:
        # EventHandler only accepts orbit
        # =============================================

        handler = EventHandler(
            orbit
        )

        handler.process()

    except Exception as e:

        print(

            f"\nEventHandler failed: {e}"

        )

        import traceback

        traceback.print_exc()

    # =================================================
    # DONE
    # =================================================

    print("\nPipeline completed.\n")

# =================================================
# ENTRY
# =================================================

if __name__ == "__main__":

    main()