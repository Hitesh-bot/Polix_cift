# polix/POLIXDetector.py

import numpy as np
from astropy.io import fits
from Detectors.Detector import Detector
class POLIX(Detector):

    # =================================================
    # INIT
    # =================================================

    def __init__(self):

        # -------------------------------------------------
        # DETECTOR ID
        # -------------------------------------------------

        self.id = "P"

        # -------------------------------------------------
        # PHYSICAL DETECTORS
        # -------------------------------------------------

        self.quadrants = [0, 1, 2, 3, 4]

        # -------------------------------------------------
        # QUADRANT NAMES
        # -------------------------------------------------

        self.quadnames = [
            'A',
            'B',
            'C',
            'D',
            'S'
        ]

        # -------------------------------------------------
        # COINCIDENCE THRESHOLD
        # -------------------------------------------------

        self.cutoff = 2

        # -------------------------------------------------
        # TIMESCALES
        # -------------------------------------------------

        self.time_bins = [
            0.1,
            0.5,
            1.0
        ]

        # -------------------------------------------------
        # ENERGY BANDS
        # -------------------------------------------------

        self.energy_bands = {

            0: (8, 30)

        }

        # -------------------------------------------------
        # SPECTROGRAM PARAMETERS
        # -------------------------------------------------

        self.emin = 8

        self.emax = 30

        self.ebin = 1

    # =================================================
    # GET BINNED HISTOGRAM
    # =================================================

    def get_binned_hist(
        self,
        orbit,
        triggers
    ):

        # -------------------------------------------------
        # LOAD EVENTS
        # -------------------------------------------------

        with fits.open(
            orbit.fits_file
        ) as hdul:

            data = hdul[1].data

            time = data["Time"]

            det = data["DETECTOR"]

            pha = data["PHA1"]

        # -------------------------------------------------
        # SIMPLE POLIX ENERGY CALIBRATION
        # -------------------------------------------------

        emin_pha = 554

        emax_pha = 2077

        mask = (
            (pha >= emin_pha)
            &
            (pha <= emax_pha)
        )

        time = time[mask]

        det = det[mask]

        pha = pha[mask]

        # -------------------------------------------------
        # FAKE ENERGY SCALE
        # -------------------------------------------------

        energy = np.interp(

            pha,

            [emin_pha, emax_pha],

            [8, 30]

        )

        # -------------------------------------------------
        # ENERGY BINS
        # -------------------------------------------------

        ebins = np.arange(

            self.emin,

            self.emax + self.ebin,

            self.ebin
        )

        # -------------------------------------------------
        # OUTPUT CONTAINERS
        # -------------------------------------------------

        hists = []

        time_arrs = []

        # -------------------------------------------------
        # BUILD HISTOGRAMS
        # -------------------------------------------------

        for tbin, (
            trigger,
            last_trigger
        ) in zip(
            self.time_bins,
            triggers
        ):

            # ---------------------------------------------
            # TIME WINDOW
            # ---------------------------------------------

            tmin = trigger - tbin * 50

            tmax = last_trigger + tbin * 50

            time_arr = np.arange(

                tmin,

                tmax + tbin,

                tbin
            )

            # ---------------------------------------------
            # QUAD HISTOGRAMS
            # ---------------------------------------------

            quad_hists = []

            for quad in range(4):

                qmask = (det == quad)

                hist = np.histogram2d(

                    time[qmask],

                    energy[qmask],

                    bins=(time_arr, ebins)

                )[0]

                quad_hists.append(hist)

            # ---------------------------------------------
            # STORE
            # ---------------------------------------------

            time_arrs.append(time_arr)

            hists.append(quad_hists)

        # -------------------------------------------------
        # RETURN
        # -------------------------------------------------

        return (

            time_arrs,

            [ebins] * 4,

            hists
        )