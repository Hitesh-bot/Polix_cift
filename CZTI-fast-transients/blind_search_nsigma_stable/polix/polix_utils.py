from astropy.io import fits
import numpy as np


def load_polix_events(filename):

    with fits.open(filename) as hdul:
        data = hdul[1].data

        time = data["Time"]
        det = data["DETECTOR"]
        pha = data["PHA1"]

    return time, det, pha


def apply_energy_cut(time, det, pha):

    # 8–30 keV calibration (POLIX)
    emin_pha = 554
    emax_pha = 2077

    mask = (pha >= emin_pha) & (pha <= emax_pha)

    return time[mask], det[mask]