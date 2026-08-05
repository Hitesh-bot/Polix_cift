# polix/POLIXOrbit.py

import os
import sqlite3
import logging

import numpy as np

from astropy.io import fits
from astropy.table import Table

from Lightcurve import Lightcurve

from polix.POLIXDetector import POLIX
from polix.POLIXStatus import ORB_STATUS


class POLIXOrbit:

    # =================================================
    # INIT
    # =================================================

    def __init__(self, fits_file, config):

        self.fits_file = fits_file

        self.config = config

        # -------------------------------------------------
        # LOGGER
        # -------------------------------------------------

        self.logger = logging.getLogger("POLIX")

        self.logger.setLevel(logging.INFO)

        # -------------------------------------------------
        # RESULT DIRS
        # -------------------------------------------------

        self.result_dir = "results"

        os.makedirs(self.result_dir, exist_ok=True)

        os.makedirs(
            f"{self.result_dir}/plots",
            exist_ok=True
        )

        os.makedirs(
            f"{self.result_dir}/lcs",
            exist_ok=True
        )

        # -------------------------------------------------
        # DETECTORS
        # -------------------------------------------------

        self.dets = [POLIX()]

        # -------------------------------------------------
        # SPLITS
        # -------------------------------------------------

        self.num_splits = 1

        # -------------------------------------------------
        # STORAGE
        # -------------------------------------------------

        self.lc = []

        self.events = []

        self.super_events = []

        self.event_map = []

        # -------------------------------------------------
        # ORBIT INFO
        # -------------------------------------------------

        self.orbit = "POLIX"

        self.obsid = "POLIX"

        self.data_dir = fits_file

        self.db = "polix.db"

        # -------------------------------------------------
        # STATUS
        # -------------------------------------------------

        self.status = ORB_STATUS.INITIALIZED

        # -------------------------------------------------
        # LOAD EVENT FILE
        # -------------------------------------------------

        with fits.open(self.fits_file) as hdul:

            data = hdul[1].data

            self.starttime = np.min(data["Time"])

            self.endtime = np.max(data["Time"])

        print(
            f"Orbit loaded "
            f"({self.starttime:.2f} → {self.endtime:.2f})"
        )

        # -------------------------------------------------
        # BUILD REAL SAA SPLITS
        # -------------------------------------------------
        
        self.build_saa_splits()
        # -------------------------------------------------
        # BUILD LIGHTCURVES
        # -------------------------------------------------

        self.bin_and_store_data()
    # =================================================
    # LOAD EVENTS
    # =================================================

    def load_events(self):

        with fits.open(self.fits_file) as hdul:

            data = hdul[1].data

            time = data["Time"]

            det = data["DETECTOR"]

            pha = data["PHA1"]

        return time, det, pha

    # =================================================
    # ENERGY CUT
    # =================================================

    def apply_energy_cut(self, time, det, pha):

        emin_pha = 554

        emax_pha = 2077

        mask = (

            (pha >= emin_pha)
            &
            (pha <= emax_pha)

        )

        return time[mask], det[mask]

    # =================================================
    # BUILD LIGHTCURVE
    # =================================================

    def build_lightcurve(self, tbin):

        time, det, pha = self.load_events()

        time, det = self.apply_energy_cut(
            time,
            det,
            pha
        )

        bins = np.arange(

            time.min(),
            time.max() + tbin,
            tbin

        )

        tbins = 0.5 * (
            bins[:-1] + bins[1:]
        )

        rates = []

        for q in range(4):

            counts, _ = np.histogram(

                time[det == q],
                bins=bins

            )

            rates.append(
                counts / tbin
            )

        rates = np.array(rates)

        mask = np.zeros_like(
            rates,
            dtype=bool
        )

        return tbins, rates, mask

    # =================================================
    # SAVE LC FILES
    # =================================================

    def save_lc_files(
        self,
        tbins,
        rates,
        tbin
    ):

        for split in [0, 3]:

            # ---------------------------------------------
            # QUADRANTS
            # ---------------------------------------------

            for q in range(4):

                outfile = (

                    f"{self.result_dir}/lcs/"
                    f"POLIX_{tbin}_{split}_Q{q}.lc"

                )

                tab = Table()

                tab["time"] = tbins

                tab["rate"] = rates[q]

                tab.write(

                    outfile,

                    overwrite=True,

                    format="fits"

                )

            # ---------------------------------------------
            # SUM QUAD
            # ---------------------------------------------

            outfile = (

                f"{self.result_dir}/lcs/"
                f"POLIX_{tbin}_{split}_QS.lc"

            )

            tab = Table()

            tab["time"] = tbins

            tab["rate"] = np.sum(
                rates,
                axis=0
            )

            tab.write(

                outfile,

                overwrite=True,

                format="fits"

            )

    # =================================================
    # BUILD ALL LIGHTCURVES
    # =================================================
    
    def build_saa_splits(self):

    import glob

    directory = os.path.dirname(
        self.fits_file
    )

    mkf_files = glob.glob(
        os.path.join(
            directory,
            "*_HK_*.mkf"
        )
    )

    if len(mkf_files) == 0:

        print(
            "WARNING: No MKF file found."
        )

        self.split_start = [
            self.starttime
        ]

        self.split_end = [
            self.endtime
        ]

        self.saa_start = []

        self.saa_end = []

        self.num_splits = 1

        return

    mkf_file = mkf_files[0]

    mkf = fits.open(
        mkf_file
    )[1].data

    time = mkf["TIME"]

    saa = (
        (mkf["FE1_SAA"] == 1)
        |
        (mkf["FE2_SAA"] == 1)
        |
        (mkf["FE3_SAA"] == 1)
        |
        (mkf["FE4_SAA"] == 1)
    ).astype(int)

    changes = np.where(
        saa[1:] != saa[:-1]
    )[0]

    self.saa_start = []

    self.saa_end = []

    for idx in changes:

        if (
            saa[idx] == 0
            and
            saa[idx + 1] == 1
        ):

            self.saa_start.append(
                time[idx]
            )

        elif (
            saa[idx] == 1
            and
            saa[idx + 1] == 0
        ):

            self.saa_end.append(
                time[idx]
            )

    buffer_time = self.config.get(
        "SAA_buffer_time",
        100.0
    )

    self.saa_start = [
        t - buffer_time
        for t in self.saa_start
    ]

    self.saa_end = [
        t + buffer_time
        for t in self.saa_end
    ]

    self.split_start = [
        self.starttime
    ]

    self.split_end = []

    for t in self.saa_end:
        self.split_start.append(t)

    for t in self.saa_start:
        self.split_end.append(t)

    self.split_end.append(
        self.endtime
    )

    keep_start = []

    keep_end = []

    min_time = self.config.get(
        "split_min_time",
        100.0
    )

    for s, e in zip(
        self.split_start,
        self.split_end
    ):

        if (
            e - s
            >= min_time
        ):

            keep_start.append(
                s
            )

            keep_end.append(
                e
            )

    self.split_start = keep_start

    self.split_end = keep_end

    self.num_splits = len(
        self.split_start
    )

    print("\n===== SPLIT INFO =====")

    print(
        f"Number of splits = "
        f"{self.num_splits}"
    )

    for i in range(
        self.num_splits
    ):

        print(
            f"Split {i}: "
            f"{self.split_start[i]:.2f}"
            f" -> "
            f"{self.split_end[i]:.2f}"
        )


    def bin_and_store_data(self):

        self.lc = []

        detector = self.dets[0]

        det_lcs = []

        split0_dict = {}

        split3_dict = {}

        for tbin in detector.time_bins:

            tbins, rates, mask = self.build_lightcurve(
                tbin
            )

            # ---------------------------------------------
            # SAVE FITS LC FILES
            # ---------------------------------------------

            self.save_lc_files(
                tbins,
                rates,
                tbin
            )

            # ---------------------------------------------
            # SPLIT 0 LC
            # ---------------------------------------------

            lc0 = Lightcurve(

                orbit=self.orbit,

                split=0,

                tbin=tbin,

                ebin=0,

                det=detector,

                config=self.config,

                logger=self.logger

            )

            lc0.set_lc(
                tbins,
                rates,
                mask
            )

            split0_dict[(tbin, 0)] = lc0

            # ---------------------------------------------
            # SPLIT 3 LC
            # ---------------------------------------------

            lc3 = Lightcurve(

                orbit=self.orbit,

                split=3,

                tbin=tbin,

                ebin=0,

                det=detector,

                config=self.config,

                logger=self.logger

            )

            lc3.set_lc(
                tbins,
                rates,
                mask
            )

            split3_dict[(tbin, 0)] = lc3

        # -------------------------------------------------
        # STORE SPLITS
        # -------------------------------------------------

        det_lcs.append(split0_dict)

        det_lcs.append(split0_dict.copy())

        det_lcs.append(split0_dict.copy())

        det_lcs.append(split3_dict)

        self.lc.append(det_lcs)

        self.status = ORB_STATUS.BINNED

    # =================================================
    # DETREND
    # =================================================

    def detrend_lcs(self):

        for d, det in enumerate(self.dets):

            for split in range(self.num_splits):

                for tbin in det.time_bins:

                    for ebin in det.energy_bands.keys():

                        self.lc[d][split][
                            (tbin, ebin)
                        ].detrend()

        self.status = ORB_STATUS.DETRENDED

        print(
            f"Orbit status = {self.status}"
        )

    # =================================================
    # FIND SPLIT
    # =================================================

    def find_split(self, time):

    for i in range(self.num_splits):

        if (
            self.split_start[i]
            <= time <=
            self.split_end[i]
        ):
            return i

    return -1

    # =================================================
    # CREATE SUPEREVENTS
    # =================================================

    def create_superevents(self):

        if len(self.events) == 0:

            return

        self.events.sort(

            key=lambda x: x["triggertime"]

        )

        trigger_times = np.array([

            ev["triggertime"]

            for ev in self.events

        ])

        grouped_trigger_times = []

        if len(trigger_times) == 1:

            grouped_trigger_times.append(

                [trigger_times[0]]

            )

        else:

            deltas = (

                trigger_times[1:]
                -
                trigger_times[:-1]

            )

            boundaries = 1 + np.where(
                deltas > 5
            )[0]

            boundaries = np.concatenate(
                [[0], boundaries]
            )

            boundaries = np.concatenate(
                [boundaries, [len(trigger_times)]]
            )

            for i in range(
                len(boundaries)-1
            ):

                grouped_trigger_times.append(

                    trigger_times[
                        boundaries[i]:
                        boundaries[i+1]
                    ]

                )

        ind = 0

        for group in grouped_trigger_times:

            group_events = self.events[
                ind:ind+len(group)
            ]

            coincs = []

            for ev in group_events:

                try:

                    c = int(

                        ev["coincs"]
                        .strip("[")
                        .strip("]")

                    )

                    coincs.append(c)

                except:

                    pass

            if len(coincs) == 0:

                max_coinc = 0

            else:

                max_coinc = max(coincs)

            triggertime_isot = str(
                float(group[0])
            )

            super_event = [

                'S'+str(group[0]),

                float(group[0]),

                len(group),

                self.orbit,

                self.data_dir,

                triggertime_isot,

                max_coinc

            ]

            self.super_events.append(
                super_event
            )

            evtids = [

                event["eventid"]

                for event in group_events

            ]

            ind += len(group)

            for evtid in evtids:

                self.event_map.append([

                    evtid,

                    super_event[0]

                ])

        self.status = ORB_STATUS.SUPEREVENTS

    # =================================================
    # STORE DATABASE
    # =================================================

    def store_in_table(self):

        if os.path.exists(self.db):

            os.remove(self.db)

        conn = sqlite3.connect(
            self.db
        )

        cur = conn.cursor()

        # =================================================
        # EVENTS TABLE
        # =================================================

        cur.execute("""

        CREATE TABLE polix_events (

            eventid TEXT,
            triggertime REAL,
            detector TEXT,
            time_bin REAL,
            snr REAL,
            snr_list TEXT,
            quads TEXT,
            badquads TEXT,
            coincs TEXT

        )

        """)

        for ev in self.events:

            cur.execute("""

            INSERT INTO polix_events
            VALUES (?,?,?,?,?,?,?,?,?)

            """, (

                ev["eventid"],
                ev["triggertime"],
                ev["detector"],
                ev["time_bin"],
                ev["snr"],
                ev["snr_list"],
                ev["quads"],
                ev["badquads"],
                ev["coincs"]

            ))

        # =================================================
        # SUPEREVENTS TABLE
        # =================================================

        cur.execute("""

        CREATE TABLE superevents (

            super_eventid TEXT,

            triggertime REAL,

            num_events INTEGER,

            orbit TEXT,

            orbit_path TEXT,

            triggertime_isot TEXT,

            coinc INTEGER,

            tag TEXT,

            status TEXT,

            czt_t90 REAL,

            veto_t90 REAL,

            czt_t05 REAL,

            czt_t95 REAL,

            czt_pre REAL,

            czt_post REAL,

            czt_total_counts REAL,

            czt_peak_rate REAL,

            czt_background_rate REAL,

            czt_t90_rejection_fraction REAL,

            czt_quadrants_used TEXT,

            czt_time_of_peak_rate REAL,

            veto_t05 REAL,

            veto_t95 REAL,

            veto_pre REAL,

            veto_post REAL,

            veto_total_counts REAL,

            veto_peak_rate REAL,

            veto_background_rate REAL,

            veto_t90_rejection_fraction REAL,

            veto_quadrants_used TEXT,

            veto_time_of_peak_rate REAL,

            time_since_saa REAL,

            time_to_saa REAL

        )

        """)

        for se in self.super_events:

            if len(se) == 7:

                se = se + [

                    "",          # tag

                    "NEW",       # status

                    np.nan,      # czt_t90

                    np.nan,      # veto_t90

                    np.nan,      # czt_t05

                    np.nan,      # czt_t95

                    np.nan,      # czt_pre

                    np.nan,      # czt_post

                    np.nan,      # czt_total_counts

                    np.nan,      # czt_peak_rate

                    np.nan,      # czt_background_rate

                    np.nan,      # czt_t90_rejection_fraction

                    "",          # czt_quadrants_used

                    np.nan,      # czt_time_of_peak_rate

                    np.nan,      # veto_t05

                    np.nan,      # veto_t95

                    np.nan,      # veto_pre

                    np.nan,      # veto_post

                    np.nan,      # veto_total_counts

                    np.nan,      # veto_peak_rate

                    np.nan,      # veto_background_rate

                    np.nan,      # veto_t90_rejection_fraction

                    "",          # veto_quadrants_used

                    np.nan,      # veto_time_of_peak_rate

                    999999.0,    # time_since_saa

                    999999.0     # time_to_saa

                ]

            cur.execute("""

            INSERT INTO superevents
            VALUES (
                ?,?,?,?,?,?,?,?,?,?,
                ?,?,?,?,?,?,?,?,?,?,
                ?,?,?,?,?,?,?,?,?,?,
                ?,?,?
            )

            """, tuple(se))

        # =================================================
        # EVENT MAP
        # =================================================

        cur.execute("""

        CREATE TABLE event_map (

            eventid TEXT,

            super_eventid TEXT

        )

        """)

        for row in self.event_map:

            cur.execute("""

            INSERT INTO event_map
            VALUES (?,?)

            """, tuple(row))

        conn.commit()

        conn.close()

        print(
            "Database written → polix.db"
        )