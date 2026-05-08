import sys
import os
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

import numpy as np
from Lightcurve import Lightcurve


class DummyDetector:
    def __init__(self):
        self.id = "POLIX"
        self.energy_bands = [(8, 30)]
        self.num_quads = 4
        self.name = "POLIX"


class CIFTAdapter:

    def __init__(self, config, logger):
        self.config = config
        self.logger = logger
        self.det = DummyDetector()

    def build_lc(self, time, rates, mask):

        if len(time) > 1:
            tbin = np.median(np.diff(time))
        else:
            tbin = 1.0

        lc = Lightcurve(
            orbit=0,
            split=0,
            tbin=tbin,
            ebin=0,
            det=self.det,
            config=self.config,
            logger=self.logger
        )

        lc.set_lc(time, rates, mask)

        try:
            lc.detrend()
        except Exception as e:
            self.logger.warning(f"Detrend failed: {e}")

        return lc