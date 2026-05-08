# polix/polix_orbit.py

import os
import numpy as np
import pandas as pd


class DummyDetector:
    def __init__(self, name, rates, time):
        self.name = name
        self.id = name
        self.rates = rates
        self.time = time


class DummyOrbit:
    """
    CIFT-compatible Orbit mock for POLIX
    """

    def __init__(self, lc, config, logger):

        self.lc = lc
        self.config = config
        self.logger = logger

        self.orbit = "POLIX"
        self.result_dir = "results"
        os.makedirs(self.result_dir, exist_ok=True)

        self.starttime = float(lc.time[0])
        self.endtime   = float(lc.time[-1])

        # -------------------------
        # FAKE SAA SAFE VALUES
        # -------------------------
        self.saa_start = self.endtime + 1e6
        self.saa_end   = self.starttime - 1e6

        self.energy = (8, 30)
        self.quads = ["A", "B", "C", "D"]

        # -------------------------
        # DETECTORS
        # -------------------------
        self.dets = []
        det_names = ["A", "B", "C", "D"]

        for i, name in enumerate(det_names):
            det = DummyDetector(name, lc.rates[i], lc.time)
            self.dets.append(det)

        # -------------------------
        # 🔥 FAKE EVENT TABLES (CRITICAL FIX)
        # -------------------------
        self.events = {}

        for i, name in enumerate(det_names):

            df = pd.DataFrame({
                "time": lc.time,
                "rate": lc.rates[i]
            })

            self.events[name] = df

    def find_split(self, t):
        return 0

    def get_lc(self, tbin=None):
        return self.lc