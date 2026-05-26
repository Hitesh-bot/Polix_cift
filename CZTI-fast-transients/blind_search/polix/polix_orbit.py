# polix/POLIXOrbit.py

import os
import sqlite3
import numpy as np
from astropy.io import fits
import logging

from Lightcurve import Lightcurve
from polix.POLIXDetector import POLIX
from polix.POLIXStatus import ORB_STATUS


class POLIXOrbit:

    # -------------------------------------------------
    # INIT
    # -------------------------------------------------

    def __init__(self, fits_file, config):

        self.fits_file = fits_file

        self.config = config

        # -------------------------------------------------
        # LOGGER
        # -------------------------------------------------

        self.logger = logging.getLogger("POLIX")

        self.logger.setLevel(logging.INFO)

        # -------------------------------------------------
        # DIRECTORIES
        # -------------------------------------------------

        self.result_dir = "results"

        os.makedirs(self.result_dir, exist_ok=True)

        os.makedirs(
            f"{self.result_dir}/plots",
            exist_ok=True
        )

        # -------------------------------------------------
        # DATABASE
        # -------------------------------------------------

        self.db = "polix.db"

        # -------------------------------------------------
        # DETECTORS
        # -------------------------------------------------

        self.dets = [POLIX()]

        # -------------------------------------------------
        # ORBIT INFO
        # -------------------------------------------------

        self.orbit = "POLIX"

        self.obsid = "POLIX"

        self.data_dir = fits_file

        # -------------------------------------------------
        # SPLITS
        # -------------------------------------------------

        self.num_splits = 1

        self.split_start = []

        self.split_end = []

        # -------------------------------------------------
        # EVENTS
        # -------------------------------------------------

        self.events = []

        self.super_events = []

        self.event_map = []

        # -------------------------------------------------
        # LC STORAGE
        # -------------------------------------------------

        self.lc = []

        # -------------------------------------------------
        # STATUS
        # -------------------------------------------------

        self.status = ORB_STATUS.INITIALIZED

        # -------------------------------------------------
        # LOAD EVENTS
        # -------------------------------------------------

        self.time, self.det, self.pha = self.load_events()

        self.starttime = np.min(self.time)

        self.endtime = np.max(self.time)

        # -------------------------------------------------
        # FAKE SAA
        # -------------------------------------------------

        self.saa_start = []

        self.saa_end = []

        # -------------------------------------------------
        # SINGLE SPLIT
        # -------------------------------------------------

        self.split_start = [self.starttime]

        self.split_end = [self.endtime]

        # -------------------------------------------------
        # BUILD LC
        # -------------------------------------------------

        self.bin_and_store_data()

    # -------------------------------------------------
    # LOAD EVENTS
    # -------------------------------------------------

    def load_events(self):

        with fits.open(self.fits_file) as hdul:

            data = hdul[1].data

            time = data["Time"]

            det = data["DETECTOR"]

            pha = data["PHA1"]

        return time, det, pha

    # -------------------------------------------------
    # ENERGY CUT
    # -------------------------------------------------

    def apply_energy_cut(self):

        emin_pha = 554

        emax_pha = 2077

        mask = (
            (self.pha >= emin_pha)
            &
            (self.pha <= emax_pha)
        )

        return (
            self.time[mask],
            self.det[mask]
        )

    # -------------------------------------------------
    # BUILD LC
    # -------------------------------------------------

    def build_lightcurve(self, tbin):

        time, det = self.apply_energy_cut()

        bins = np.arange(
            time.min(),
            time.max(),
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

            rates.append(counts / tbin)

        rates = np.array(rates)

        mask = np.zeros_like(
            rates,
            dtype=bool
        )

        return tbins, rates, mask

    # -------------------------------------------------
    # BUILD LC HIERARCHY
    # -------------------------------------------------

    def bin_and_store_data(self):

        self.lc = []

        detector = self.dets[0]

        det_lcs = []

        split_dict = {}

        for tbin in detector.time_bins:

            tbins, rates, mask = self.build_lightcurve(tbin)

            lc = Lightcurve(
                orbit=self.orbit,
                split=0,
                tbin=tbin,
                ebin=0,
                det=detector,
                config=self.config,
                logger=self.logger
            )

            lc.set_lc(
                tbins,
                rates,
                mask
            )

            split_dict[(tbin, 0)] = lc

        det_lcs.append(split_dict)

        self.lc.append(det_lcs)

        self.status = ORB_STATUS.BINNED

    # -------------------------------------------------
    # DETREND
    # -------------------------------------------------

    def detrend_lcs(self):

        for d, det in enumerate(self.dets):

            for split in range(self.num_splits):

                for tbin in det.time_bins:

                    for ebin in det.energy_bands.keys():

                        self.lc[d][split][(tbin, ebin)].detrend()

        self.status = ORB_STATUS.DETRENDED

    # -------------------------------------------------
    # FIND SPLIT
    # -------------------------------------------------

    def find_split(self, time):

        return 0

    # -------------------------------------------------
    # CREATE SUPEREVENTS
    # -------------------------------------------------

    def create_superevents(self):

        if len(self.events) == 0:

            return

        # ---------------------------------------------
        # SORT EVENTS
        # ---------------------------------------------

        self.events.sort(
            key=lambda x: x[1]
        )

        trigger_times = np.array([
            ev[1]
            for ev in self.events
        ])

        # ---------------------------------------------
        # GROUPING
        # ---------------------------------------------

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

        # ---------------------------------------------
        # BUILD SUPEREVENTS
        # ---------------------------------------------

        ind = 0

        for group in grouped_trigger_times:

            super_event = [

                'S'+str(group[0]),

                group[0].item(),

                len(group),

                self.orbit,

                self.data_dir
            ]

            self.super_events.append(
                super_event
            )

            evtids = [

                event[0]

                for event in self.events[
                    ind:ind+len(group)
                ]
            ]

            ind += len(group)

            for evtid in evtids:

                self.event_map.append([
                    evtid,
                    super_event[0]
                ])

        self.status = ORB_STATUS.SUPEREVENTS

    # -------------------------------------------------
    # STORE DB
    # -------------------------------------------------

    def store_in_table(self):

        con = sqlite3.connect(self.db)

        cur = con.cursor()

        # ---------------------------------------------
        # EVENTS TABLE
        # ---------------------------------------------

        cur.execute("""

        CREATE TABLE IF NOT EXISTS polix_events (

            eventid TEXT,

            triggertime REAL,

            orbit TEXT,

            time_bin REAL,

            total_significance REAL,

            band_significances TEXT,

            det_quads TEXT,

            bad_quads TEXT,

            peak_maps TEXT
        )

        """)

        # ---------------------------------------------
        # SUPEREVENT TABLE
        # ---------------------------------------------

        cur.execute("""

        CREATE TABLE IF NOT EXISTS superevents (

            super_eventid TEXT,

            triggertime REAL,

            num_events INTEGER,

            orbit TEXT,

            orbit_path TEXT
        )

        """)

        # ---------------------------------------------
        # EVENT MAP
        # ---------------------------------------------

        cur.execute("""

        CREATE TABLE IF NOT EXISTS event_map (

            eventid TEXT,

            super_eventid TEXT
        )

        """)

        # ---------------------------------------------
        # INSERT EVENTS
        # ---------------------------------------------

        for ev in self.events:

            cur.execute("""

            INSERT INTO polix_events
            VALUES (?,?,?,?,?,?,?,?,?)

            """, ev[:9])

        # ---------------------------------------------
        # INSERT SUPEREVENTS
        # ---------------------------------------------

        for se in self.super_events:

            cur.execute("""

            INSERT INTO superevents
            VALUES (?,?,?,?,?)

            """, se)

        # ---------------------------------------------
        # INSERT EVENT MAP
        # ---------------------------------------------

        for em in self.event_map:

            cur.execute("""

            INSERT INTO event_map
            VALUES (?,?)

            """, em)

        con.commit()

        con.close()

        self.status = ORB_STATUS.STORED