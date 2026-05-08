import sys
import os
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

import numpy as np

from Algorithms.Nsigma import Nsigma
from Algorithms.TopN import TopN
from Algorithms.SumThreshold import SumThreshold


class CIFTRunner:
    """
    Runs CIFT detection algorithms.
    Uses ONLY CIFT decision logic (no custom thresholds).
    """

    def __init__(self, config, logger):

        self.config = config
        self.logger = logger

        self.algorithms = [Nsigma, TopN, SumThreshold]

    def run(self, lc):

        results = {}

        for Algo in self.algorithms:

            algo = Algo(self.config, self.logger)

            # 🔥 PURE CIFT DETECTION
            peak_map, metadata = algo.find_peaks(lc)

            combined = peak_map[-1]
            inds = np.where(combined)[0]

            detections = []

            det_names = ["A", "B", "C", "D"]

            for ind in inds:

                t, sig, bad = lc.get_stats(ind)

                # 🔥 Use CIFT detector flags
                active_dets = [
                    det_names[i]
                    for i in range(len(det_names))
                    if peak_map[i, ind]
                ]

                detections.append({
                    "time": float(t),
                    "significance": sig,
                    "detectors": active_dets,
                    "algorithm": Algo.__name__
                })

            results[Algo.__name__] = detections

        return results