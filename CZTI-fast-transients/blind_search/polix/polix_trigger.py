# polix/polix_trigger.py

import os
import sys
import yaml
import argparse
import numpy as np
import logging
from t90_polix import plot_t90
BASE_DIR = os.path.abspath(
    os.path.join(os.path.dirname(__file__), "..")
)
sys.path.append(BASE_DIR)

# -------------------------
# IMPORTS
# -------------------------
from polix_utils import load_polix_events, apply_energy_cut
from cift_adapter import CIFTAdapter

# CIFT algorithm
from Algorithms.Nsigma import Nsigma

# T90 module
from t90_polix import plot_t90


# -------------------------
# LOGGER
# -------------------------
def setup_logger():
    logger = logging.getLogger("POLIX")
    logger.setLevel(logging.INFO)
    logger.addHandler(logging.StreamHandler())
    return logger


# -------------------------
# LIGHTCURVE BUILDER
# -------------------------
def build_lightcurve(time, det, bin_size):

    bins = np.arange(time.min(), time.max(), bin_size)
    t = 0.5 * (bins[:-1] + bins[1:])

    rates = []

    for d in range(4):
        counts, _ = np.histogram(time[det == d], bins=bins)
        rates.append(counts / bin_size)

    rates = np.array(rates)

    mask = np.zeros_like(rates, dtype=bool)

    return t, rates, mask


# -------------------------
# EVENT SCORING
# -------------------------
def score(event):
    _, sig = event
    return np.max(sig)


def is_valid_grb(sig):
    """
    Require at least 2 detectors above 2 sigma
    """
    return np.sum(sig > 2.0) >= 2


# -------------------------
# MAIN
# -------------------------
def main():

    parser = argparse.ArgumentParser()
    parser.add_argument("--file", required=True)
    args = parser.parse_args()

    config = yaml.safe_load(open(os.path.join(BASE_DIR, "config.yaml")))
    logger = setup_logger()

    print("\nLoading POLIX data...")
    time, det, pha = load_polix_events(args.file)

    time, det = apply_energy_cut(time, det, pha)

    print("Building lightcurve...")
    t, rates, mask = build_lightcurve(time, det, 0.1)

    # -------------------------
    # CIFT LIGHTCURVE
    # -------------------------
    adapter = CIFTAdapter(config, logger)
    lc = adapter.build_lc(t, rates, mask)

    # -------------------------
    # CIFT DETECTION
    # -------------------------
    print("Running CIFT Nsigma...")

    algo = Nsigma(config, logger)
    peak_map, _ = algo.find_peaks(lc)

    inds = np.where(peak_map[-1])[0]

    if len(inds) == 0:
        print("No events detected.")
        return

    print(f"\nDetected {len(inds)} candidate bins")

    # -------------------------
    # COLLECT EVENTS
    # -------------------------
    events = []

    for ind in inds:
        t_evt, sig, _ = lc.get_stats(ind)
        events.append((t_evt, sig))

    # -------------------------
    # FILTER + SORT
    # -------------------------
    events = [e for e in events if is_valid_grb(e[1])]

    if len(events) == 0:
        print("No valid GRB candidates after filtering.")
        return

    events = sorted(events, key=score, reverse=True)

    top_events = events[:5]

    print("\n===== ANALYSIS =====")

    # -------------------------
    # ANALYZE EVENTS
    # -------------------------
    for t_evt, sig in top_events:

        print(f"\nEvent @ {t_evt:.2f} | max sigma={np.max(sig):.2f}")

        # window extraction
        window = 10  # seconds

        mask = (lc.time > t_evt - window) & (lc.time < t_evt + window)

        time_win = lc.time[mask]
        counts_win = lc.rates.sum(axis=0)[mask]

        # compute T90 + plot
        plot_t90(time_win, counts_win, t_evt)


# -------------------------
# ENTRY
# -------------------------
if __name__ == "__main__":
    main()