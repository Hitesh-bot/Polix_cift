# polix/POLIXDetector.py

import numpy as np
from astropy.io import fits
from Detectors.Detector import Detector
class POLIX(Detector):

    # =================================================
    # INIT
    # =================================================

    def __init__(self, config=None):
        """
        Args:
            config (dict, optional): if given, the keys
                polix_energy_bands, polix_cutoff and polix_time_bins
                override the defaults below. Omitting it reproduces the
                original single-band configuration exactly.
        """

        config = config or {}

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

        self.cutoff = config.get("polix_cutoff", 2)

        # -------------------------------------------------
        # TIMESCALES
        # -------------------------------------------------
        #
        # CIFT's czt_time_bins, adopted unchanged so that the
        # POLIX search runs on the same grid of timescales as
        # the CZTI blind search.
        #
        # For CZTI these are multiples of the livetime bin
        # (0.064 s), which is what forces the binary spacing.
        # POLIX needs no livetime correction, so the grid is
        # adopted purely for comparability.
        #
        # NOTE: POLIX records ~25 counts/s per detector in
        # 8-30 keV, so the 0.064 s bin holds ~1.6 counts per
        # detector. See the comment in polix_trigger.py before
        # changing this.
        # -------------------------------------------------

        self.time_bins = config.get("polix_time_bins", [
            0.064,
            0.256,
            1.024,
            4.096,
            16.384
        ])

        # -------------------------------------------------
        # ENERGY BANDS
        # -------------------------------------------------

        # One band spanning the whole calibrated range.
        #
        # MEASURED, DO NOT SUBDIVIDE WITHOUT RE-CHECKING THIS:
        #
        # Splitting 8-30 keV into sub-bands the way CIFT splits
        # 20-200 keV was tried and abandoned. At the 0.064 s time bin a
        # sub-band holds 0.3-0.8 counts per bin per detector and 46-75%
        # of bins are empty, which quantises the detrended light curve
        # so heavily that its median absolute deviation collapses to
        # EXACTLY ZERO:
        #
        #    band 0 ( 8-15 keV): med=0.000  mad=0.000  empty=46.1%
        #    band 1 (15-22 keV): med=0.000  mad=0.000  empty=57.8%
        #    band 2 (22-30 keV): med=0.000  mad=0.000  empty=74.5%
        #    band 3 ( 8-30 keV): med=15.625 mad=15.625 empty=19.9%
        #
        # SumThreshold's threshold is med + k*MAD, so with both zero it
        # is zero at every level and flags any window with a
        # non-negative mean -- roughly half of them. Nearly every bin
        # then clears the coincidence cutoff, and Algorithm.run's
        # per-event statistics loop runs millions of times. A single
        # smoke test consumed 40+ minutes of CPU without finishing.
        #
        # The full band (index 3 above) is healthy. The problem is
        # narrow bands at the finest timescale, not multi-band as such:
        # sub-bands are viable at >= 0.256 s. Anyone revisiting this
        # should restrict them to the coarser time bins.
        #
        # The parameter remains configurable so the experiment can be
        # repeated, but the default is deliberately the single band.
        self.energy_bands = config.get("polix_energy_bands", {

            0: (8, 30)

        })

        # -------------------------------------------------
        # SPECTROGRAM PARAMETERS
        # -------------------------------------------------

        self.emin = config.get("polix_emin", 8)

        self.emax = config.get("polix_emax", 30)

        self.ebin = config.get("polix_ebin", 1)

        # -------------------------------------------------
        # PULSE HEIGHT <-> ENERGY
        # -------------------------------------------------
        #
        # POLIX has no response matrix here, so energy is mapped to
        # pulse height by linear interpolation between two anchors.
        # These are the values the fixed 8-30 keV cut was written with.

        self.pha_min = config.get("polix_pha_min", 554)

        self.pha_max = config.get("polix_pha_max", 2077)

    # =================================================
    # PULSE HEIGHT <-> ENERGY
    # =================================================

    def energy_to_pha(self, energy):
        """
        Pulse height corresponding to an energy in keV.

        Inverse of the linear interpolation used for the spectrograms.
        Energies at or beyond the calibrated end points return the end
        points themselves, so a band quoted as the full range selects
        exactly the original fixed cut.
        """

        if energy <= self.emin:
            return self.pha_min

        if energy >= self.emax:
            return self.pha_max

        frac = (energy - self.emin) / (self.emax - self.emin)

        return self.pha_min + frac * (self.pha_max - self.pha_min)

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

        # Same anchors as the search-band selection. Taken from the
        # detector rather than repeated as literals, so that changing
        # polix_pha_min / polix_pha_max moves the spectrogram band with
        # the search band instead of leaving the two inconsistent.
        emin_pha = self.pha_min

        emax_pha = self.pha_max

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

            [self.emin, self.emax]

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