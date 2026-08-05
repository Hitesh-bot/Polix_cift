# polix/POLIXOrbit.py

import os
import sqlite3
import logging

import numpy as np

from astropy.io import fits
from astropy.table import Table

from Lightcurve import Lightcurve

from polix.POLIXDetector import POLIX
# CIFT's own status enum, not a POLIX copy.
#
# SuperEvent.get_lcs_and_bad_quads compares orbit.status against the
# members of THIS enum to decide whether the orbit still needs binning
# or detrending. Python never considers members of two different Enum
# classes equal, so a POLIX-local duplicate -- however identical its
# member names -- silently makes both of those checks False and
# disables CIFT's lazy-preparation path for POLIX orbits.
from Orbit import ORB_STATUS


class POLIXOrbit:

    # =================================================
    # INIT
    # =================================================

    def __init__(self, fits_file, config, mkf_file=None):

        self.fits_file = fits_file

        self.mkf_file = mkf_file

        self.config = config

        # -------------------------------------------------
        # SAA / SPLIT PARAMETERS (same names as CIFT)
        # -------------------------------------------------

        self.SAA_buffer_time = config.get("SAA_buffer_time", 100.0)

        self.split_min_time = config.get("split_min_time", 100.0)

        # Mission-time epoch, for the triggertime_isot columns. MJDREF is
        # 59945.0 = 2023-01-01 00:00:00 UTC for XPoSat, against 2010-01-01
        # for AstroSat -- so CIFT's astrosat_to_isot() cannot be reused.
        self.mjdref = config.get("polix_mjdref", 59945.0)

        # -------------------------------------------------
        # LOGGER
        # -------------------------------------------------

        self.logger = logging.getLogger("POLIX")

        self.logger.setLevel(logging.INFO)

        # -------------------------------------------------
        # DETECTORS
        # -------------------------------------------------

        self.dets = [POLIX(config)]

        # -------------------------------------------------
        # SPLITS
        # -------------------------------------------------
        #
        # Set by build_splits() below, mirroring
        # Orbit.get_orbit_info() / Orbit.split_on_SAA().
        #
        # NOTE: this used to be a hardcoded 4, with splits
        # 0/1/2 holding the *same* Lightcurve objects and
        # split 3 holding a byte-identical copy.
        # Algorithm.run() loops over range(num_splits), so
        # every algorithm ran 4x on identical data and
        # emitted 4 identical rows per detection (identical
        # eventid). That quadrupled the runtime of
        # SumThreshold -- by far the most expensive
        # algorithm -- and inflated num_events 4x.
        #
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

        self.obsid = "POLIX"

        self.data_dir = fits_file

        # Must be the same database Cumsum uses, which it reads
        # from config['db']. Keeping a second hardcoded path
        # here would let the two diverge silently, with the
        # witness cutoffs written to one file and the events to
        # another.
        self.db = config.get("db", "polix.db")

        # -------------------------------------------------
        # STATUS
        # -------------------------------------------------

        self.status = ORB_STATUS.INITIALIZED

        # -------------------------------------------------
        # LOAD EVENT FILE
        # -------------------------------------------------

        time, det, pha = self.load_events()

        self.starttime = np.min(time)

        self.endtime = np.max(time)

        # -------------------------------------------------
        # ORBIT IDENTIFIER
        # -------------------------------------------------
        #
        # CIFT identifies an orbit by an integer orbit number
        # and Algorithms.Cumsum relies on that: it collects
        # witness cutoffs from orbits within +/- orbit_window
        # by doing int(lc.orbit) +/- window. A non-numeric
        # label makes int() raise, so Cumsum cannot run at all.
        #
        # We therefore label a POLIX observation with the
        # integer part of its start time, as a plain decimal
        # string.
        #
        # It must be written exactly as str(int(...)) with no
        # padding. Cumsum builds its query bounds as
        #     str(int(lc.orbit) - window), str(... + window)
        # and compares them against the TEXT orbit column, so
        # the stored label and the reconstructed bounds have to
        # be in the same format. A zero-padded label such as
        # '0036895246' never matches the bound '36895241' under
        # the lexicographic comparison SQLite applies to TEXT.
        #
        # Observations are days apart, so the +/- orbit_window
        # range of a few seconds selects only this observation.
        # Its 14 good windows then act as each other's
        # witnesses -- exactly the quantity CIFT estimates from
        # neighbouring orbits, since each window IS one
        # satellite orbit.
        #
        # NOTE: this string is also the light curve filename
        # prefix that T90 reads back (SuperEvent passes
        # self.orbit.orbit as filename_string). save_lc_files
        # uses self.orbit for exactly that reason.
        # -------------------------------------------------

        self.orbit = str(int(self.starttime))

        print(
            f"Orbit {self.orbit} loaded "
            f"({self.starttime:.2f} → {self.endtime:.2f})"
        )

        # -------------------------------------------------
        # RESULT DIRS
        #
        # Created here, not earlier, because the path may contain
        # the orbit label and that is only known once the event
        # file has been read.
        #
        # polix_result_dir may contain "{orbit}". If it does, each
        # observation gets its own product tree, exactly as CIFT
        # separates CZTI orbits with
        #     result_dir_format: '.../{obsid}/czti/orbit/{orbit}'
        #
        # This is not cosmetic. Algorithm.run names its diagnostic
        # plots
        #     {result_dir}/plots/{Algorithm}/{id}{det}_{split}_{tbin}.pdf
        # with no observation in the filename, so a shared result
        # directory means every observation overwrites the plots of
        # the one before.
        # -------------------------------------------------

        self.result_dir = config.get(
            "polix_result_dir", "results"
        ).replace("{orbit}", self.orbit)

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
        # SAA / POWER-OFF INTERVALS
        # -------------------------------------------------

        if self.mkf_file is not None:

            self.saa_start, self.saa_end = self.find_saa()

        else:

            self.logger.warning(
                "No mkf file given -- falling back to "
                "photon-gap inference for SAA. This misses "
                "the SAA entry/exit ramps, where counts are "
                "recorded but unusable. Pass --mkf."
            )

            self.saa_start, self.saa_end = self.find_data_gaps()

        # -------------------------------------------------
        # GOOD WINDOWS (SPLITS)
        # -------------------------------------------------

        self.build_splits()

        # -------------------------------------------------
        # RESIDUAL DATA GAPS
        #
        # Dropouts inside a good window that the SAA flag
        # does not cover. Masked rather than split on.
        # -------------------------------------------------

        self.gap_start, self.gap_end = self.find_data_gaps()

        # -------------------------------------------------
        # BUILD LIGHTCURVES
        # -------------------------------------------------

        self.bin_and_store_data()

    # =================================================
    # MISSION TIME -> UTC
    # =================================================

    def mission_to_isot(self, t):
        """
        UTC ISOT string for a POLIX mission time.

        Args:
            t (float): seconds since MJDREF

        Returns:
            str: ISOT timestamp, or "" if the conversion fails.
        """

        try:
            from astropy.time import Time

            return (
                Time(self.mjdref, format="mjd", scale="utc")
                + float(t) / 86400.0
            ).isot

        except Exception as e:

            self.logger.warning(f"ISOT conversion failed for {t}: {e}")

            return ""

    # =================================================
    # FIND SAA FROM MKF
    # =================================================

    def find_saa(self):
        """
        SAA and payload-off intervals from the POLIX HK/mkf file.

        This is the POLIX counterpart of Orbit.find_saa(), which
        infers SAA for CZTI from stretches where the veto counters
        stop incrementing. POLIX does not need that inference: the
        HK file carries explicit per-front-end flags.

            FE{1..4}_SAA      1 => in SAA
            FE{1..4}_HV_STAT  0 => high voltage off

        A sample is bad if ANY front end reports SAA or HV off, so
        the flags are OR-ed across the four FEs.

        As in CIFT the interval is widened by SAA_buffer_time on
        both sides. NOTE: Orbit.find_saa() applies that buffer as a
        number of mkf *rows*, which happens to equal seconds for the
        1 s CZTI mkf cadence. The POLIX HK cadence is 2 s, so here
        the buffer is converted to rows explicitly and stays a time
        in seconds, which is what the name says.

        Returns:
            tuple[list[float], list[float]]: SAA start and end times.
        """

        with fits.open(self.mkf_file) as hdul:

            data = hdul[1].data

            time = np.array(data["TIME"])

            bad = np.zeros(len(time), dtype=bool)

            for fe in range(1, 5):

                if f"FE{fe}_SAA" in data.columns.names:

                    bad |= np.array(
                        data[f"FE{fe}_SAA"]
                    ).astype(int) == 1

                if f"FE{fe}_HV_STAT" in data.columns.names:

                    bad |= np.array(
                        data[f"FE{fe}_HV_STAT"]
                    ).astype(int) == 0

        # HK is not guaranteed to be sorted
        order = np.argsort(time)

        time, bad = time[order], bad[order]

        cadence = float(np.median(np.diff(time)))

        buffer_rows = int(round(self.SAA_buffer_time / cadence))

        # Contiguous runs of bad samples
        edges = np.diff(
            np.concatenate([[0], bad.astype(int), [0]])
        )

        left = np.where(edges == 1)[0]

        right = np.where(edges == -1)[0] - 1

        saa_start = []

        saa_end = []

        for l, r in zip(left, right):

            saa_start.append(
                float(time[max(0, l - buffer_rows)])
            )

            saa_end.append(
                float(time[min(len(time) - 1, r + buffer_rows)])
            )

        self.logger.info(
            f"mkf cadence {cadence} s, "
            f"SAA buffer {self.SAA_buffer_time} s "
            f"= {buffer_rows} rows"
        )

        print(

            f"SAA from mkf: {len(saa_start)} intervals, "
            f"{sum(e - s for s, e in zip(saa_start, saa_end)):.0f} s "
            f"of {self.endtime - self.starttime:.0f} s"

        )

        return saa_start, saa_end

    # =================================================
    # BUILD SPLITS
    # =================================================

    def build_splits(self):
        """
        Turn the SAA intervals into good observing windows.

        Identical construction to Orbit.get_orbit_info(): the
        splits are the complement of the SAA intervals within
        [starttime, endtime], and any window shorter than
        split_min_time is dropped.
        """

        self.split_start = [self.starttime]

        self.split_end = []

        for t in self.saa_end:

            self.split_start.append(t)

        for t in self.saa_start:

            self.split_end.append(t)

        self.split_end.append(self.endtime)

        # Drop windows that are too short to detrend / search
        for i in reversed(range(len(self.split_start))):

            if (
                self.split_end[i] - self.split_start[i]
                < self.split_min_time
            ):

                self.split_start.pop(i)

                self.split_end.pop(i)

        self.num_splits = len(self.split_start)

        good_time = sum(
            e - s
            for s, e in zip(self.split_start, self.split_end)
        )

        print(

            f"Splits: {self.num_splits} good windows, "
            f"{good_time:.0f} s of "
            f"{self.endtime - self.starttime:.0f} s "
            f"({100 * good_time / (self.endtime - self.starttime):.1f}%)"

        )

        self.logger.info(
            f"Splits: {list(zip(self.split_start, self.split_end))}"
        )

    # =================================================
    # LOAD EVENTS
    # =================================================

    def load_events(self):

        # -------------------------------------------------
        # Cached: the event file is ~200 MB and
        # build_lightcurve() is called once per time bin.
        # -------------------------------------------------

        if getattr(self, "_events", None) is None:

            with fits.open(self.fits_file) as hdul:

                data = hdul[1].data

                self._events = (

                    np.array(data["Time"]),

                    np.array(data["DETECTOR"]),

                    np.array(data["PHA1"])

                )

        return self._events

    # =================================================
    # FIND DATA GAPS
    # =================================================

    def find_data_gaps(self, min_gap=None):
        """
        Locate intervals with no recorded photons.

        POLIX pointings span ~24 hr and contain SAA passages
        and payload-off stretches. CIFT gets these from the
        CZTI mkf file and splits the orbit on them
        (Orbit.split_on_SAA); there is no equivalent product
        wired up here, so we recover them straight from the
        event list: at ~90 counts/s a photon-free stretch
        longer than min_gap seconds is unambiguously dead time.

        These populate self.saa_start / self.saa_end, which
        SuperEvent uses for time_since_saa / time_to_saa, and
        are used by build_lightcurve() to mask the affected
        bins.

        Returns:
            tuple[list[float], list[float]]: gap start and
            gap end times.
        """

        if min_gap is None:
            min_gap = self.config.get("polix_min_gap", 10.0)

        time, _, _ = self.load_events()

        time = np.sort(time)

        deltas = np.diff(time)

        inds = np.where(deltas > min_gap)[0]

        gap_start = list(time[inds])

        gap_end = list(time[inds + 1])

        return gap_start, gap_end

    # =================================================
    # ENERGY CUT
    # =================================================

    def apply_energy_cut(self, time, det, pha, ebin=0):
        """
        Select events falling in one energy band.

        Args:
            time, det, pha: event arrays
            ebin (int): index into the detector's energy_bands dict

        Returns:
            tuple: the time and detector arrays for the selected events

        NOTE: POLIX has no response matrix, so energy is mapped to pulse
        height by the same linear interpolation POLIXDetector uses for its
        spectrograms. With a single 8-30 keV band this reduces exactly to
        the original fixed cut of 554 <= PHA1 <= 2077.
        """

        emin, emax = self.dets[0].energy_bands[ebin]

        emin_pha = self.dets[0].energy_to_pha(emin)

        emax_pha = self.dets[0].energy_to_pha(emax)

        mask = (

            (pha >= emin_pha)
            &
            (pha <= emax_pha)

        )

        return time[mask], det[mask]

    # =================================================
    # BUILD LIGHTCURVE
    # =================================================

    def build_lightcurve(self, tbin, ebin=0):

        time, det, pha = self.load_events()

        # Bin edges must be identical across energy bands, so that the
        # per-band light curves of one time bin are aligned bin for bin.
        # They are therefore anchored on the detector's FULL calibrated
        # range rather than on the selected band, which would otherwise
        # shift the whole grid from band to band.
        #
        # For a single-band configuration this range IS the band, so the
        # grid is identical to the one produced before multi-band support
        # was added.
        full = (
            (pha >= self.dets[0].pha_min)
            &
            (pha <= self.dets[0].pha_max)
        )

        t_first, t_last = time[full].min(), time[full].max()

        time, det = self.apply_energy_cut(
            time,
            det,
            pha,
            ebin
        )

        bins = np.arange(

            t_first,
            t_last + tbin,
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

        # -------------------------------------------------
        # MASK RESIDUAL DATA GAPS
        #
        # SAA is handled by splitting, not masking -- those
        # bins never enter a split at all. What is left are
        # short dropouts *inside* a good window.
        #
        # mask = True means "bad bin"; every CIFT algorithm
        # honours it (Nsigma passes it to sigma_clipped_stats,
        # TopN drops masked bins before taking the top N,
        # SumThreshold skips them in its running sum), and
        # Lightcurve.get_stats uses it to flag bad quadrants.
        # -------------------------------------------------

        mask = np.zeros_like(
            rates,
            dtype=bool
        )

        for gstart, gend in zip(
            self.gap_start,
            self.gap_end
        ):

            # any bin overlapping the gap
            in_gap = (

                (bins[1:] > gstart)
                &
                (bins[:-1] < gend)

            )

            mask[:, in_gap] = True

        self.logger.info(

            f"tbin {tbin}: masked "
            f"{mask[0].sum()} / {mask.shape[1]} bins "
            f"as residual data gaps"

        )

        return tbins, rates, mask

    # =================================================
    # SAVE LC FILES
    # =================================================

    def save_lc_files(
        self,
        tbins,
        rates,
        tbin,
        ebin=0
    ):

        # -------------------------------------------------
        # The number in the middle of the filename is the
        # ENERGY BAND index, not a split. T90.py builds its
        # path as
        #     {dir}/lcs/{orbit}_{tbin}_{czt_eband}_Q{q}.lc
        # with czt_eband: 3 from config.yaml.
        #
        # A single-band POLIX configuration has no band 3, so
        # each light curve is additionally written under the
        # alias 3 to satisfy that constructed path. A
        # multi-band configuration that follows CIFT's
        # convention -- sub-bands first, full range last, at
        # index 3 -- needs no alias, because band 3 then
        # genuinely exists and is the full range T90 wants.
        # -------------------------------------------------

        aliases = [ebin]

        if len(self.dets[0].energy_bands) == 1 and ebin == 0:
            aliases.append(3)

        for split in aliases:

            # ---------------------------------------------
            # QUADRANTS
            # ---------------------------------------------

            for q in range(4):

                outfile = (

                    f"{self.result_dir}/lcs/"
                    f"{self.orbit}_{tbin}_{split}_Q{q}.lc"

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
                f"{self.orbit}_{tbin}_{split}_QS.lc"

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

    def split_on_SAA(self, time_arr, rates, mask):
        """
        Slice a full-pointing lightcurve into the good windows.

        Same semantics as Orbit.split_on_SAA(): one entry per
        split, each a (time, rates, mask) tuple covering
        [split_start[i], split_end[i]].

        Args:
            time_arr (npt.NDArray): bin centres for the whole pointing
            rates (npt.NDArray): (4, nbins) quadrant rates
            mask (npt.NDArray): (4, nbins) mask, True => bad bin

        Returns:
            list[tuple]: one (time, rates, mask) tuple per split.
        """

        lcs = []

        for start, end in zip(
            self.split_start,
            self.split_end
        ):

            lind = np.searchsorted(
                time_arr, start, side="right"
            )

            rind = np.searchsorted(
                time_arr, end, side="left"
            )

            lcs.append((

                time_arr[lind:rind],

                rates[:, lind:rind],

                mask[:, lind:rind]

            ))

        assert len(lcs) == self.num_splits

        return lcs

    def bin_and_store_data(self):

        self.lc = []

        detector = self.dets[0]

        # One dict per split, exactly as CIFT lays it out:
        #   self.lc[detector][split][(tbin, ebin)]
        det_lcs = [
            {} for _ in range(self.num_splits)
        ]

        for tbin in detector.time_bins:

            for ebin in detector.energy_bands.keys():

                tbins, rates, mask = self.build_lightcurve(
                    tbin, ebin
                )

                # -----------------------------------------
                # SAVE FITS LC FILES
                #
                # Written for the FULL pointing, not per
                # split: T90 works on a continuous light
                # curve around the trigger and does not know
                # about splits.
                # -----------------------------------------

                self.save_lc_files(
                    tbins,
                    rates,
                    tbin,
                    ebin
                )

                # -----------------------------------------
                # ONE LIGHTCURVE PER GOOD WINDOW
                # -----------------------------------------

                for split, (
                    s_time,
                    s_rates,
                    s_mask
                ) in enumerate(
                    self.split_on_SAA(tbins, rates, mask)
                ):

                    if len(s_time) < 2:

                        self.logger.warning(
                            f"Split {split} has {len(s_time)} bins "
                            f"at tbin {tbin} -- skipping"
                        )

                        continue

                    lc = Lightcurve(

                        orbit=self.orbit,

                        split=split,

                        tbin=tbin,

                        ebin=ebin,

                        det=detector,

                        config=self.config,

                        logger=self.logger

                    )

                    lc.set_lc(
                        s_time,
                        s_rates,
                        s_mask
                    )

                    det_lcs[split][(tbin, ebin)] = lc

        self.lc.append(det_lcs)

        # -------------------------------------------------
        # Release the cached event list (~130 MB). Nothing
        # downstream needs it -- POLIX.get_binned_hist()
        # re-opens the file for the spectrograms.
        # -------------------------------------------------

        self._events = None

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
        """
        Index of the good window containing `time`, or -1.

        Same contract as Orbit.find_split(); SuperEvent relies
        on -1 meaning "inside SAA".
        """

        for i in range(self.num_splits):

            if (
                self.split_start[i] <= time
                and
                time <= self.split_end[i]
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

            # -----------------------------------------
            # Same rule as Orbit.create_superevents():
            # consecutive triggers closer than
            # superevent_group_time belong to one
            # superevent.
            #
            # CIFT uses 100 s for a ~1 hr CZTI orbit.
            # A POLIX pointing is ~24 hr long and
            # SumThreshold flags whole runs of bins, so
            # a shorter window is used here to stop
            # unrelated bursts merging.
            # -----------------------------------------

            boundaries = 1 + np.where(
                deltas > self.config.get(
                    "superevent_group_time", 5
                )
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

            evtids = [

                event["eventid"]

                for event in group_events

            ]

            ind += len(group)

            # -----------------------------------------
            # SINGLE-ALGORITHM REJECTION
            #
            # Mirrors Orbit.create_superevents(), which
            # throws away a superevent whose members are
            # ALL TopN-Veto, ALL SumThreshold-Veto or
            # ALL TopN-CZT.
            #
            # eventid = <algo_id><det_id><triggertime>,
            # e.g. "ETP36895254.76" -> i[1]='T' (TopN),
            # i[2]='P' (POLIX).
            #
            # POLIX has one detector, so the only rule
            # that carries over is: drop TopN-only groups.
            # SumThreshold-only groups are KEPT, exactly
            # as CIFT keeps SumThreshold-CZT-only ones.
            # -----------------------------------------

            if all(
                eid[1] == 'T' and eid[2] == self.dets[0].id
                for eid in evtids
            ):

                continue

            coincs = []

            for ev in group_events:

                try:

                    c = int(

                        ev["peak_maps"]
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

            triggertime_isot = self.mission_to_isot(group[0])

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

        # -------------------------------------------------
        # The database ACCUMULATES across observations.
        #
        # Every table is created IF NOT EXISTS and every insert is
        # INSERT OR IGNORE, so processing a second observation adds
        # to the archive instead of replacing it, and re-processing
        # the same observation is idempotent. This is how CIFT's
        # Orbit.store_in_table behaves, and it is what the primary
        # keys are for: (eventid, time_bin) on events,
        # super_eventid on superevents, eventid on event_map and
        # (obsid, orbit) on orbits.
        #
        # An earlier version dropped the three tables on entry,
        # which meant a second observation erased the first.
        # -------------------------------------------------

        # timeout matters when a bulk run has several observations
        # finishing at once; CIFT uses the same value.
        conn = sqlite3.connect(
            self.db, timeout=30
        )

        cur = conn.cursor()

        # -------------------------------------------------
        # ORBITS -- one row per observation processed
        #
        # Same columns as CIFT's orbits table, with the detector
        # prefix taken from the detector class name as CIFT does
        # (POLIX -> polix_*). This is the provenance record: what
        # was searched, over which good windows, at which
        # timescales. It is also what makes a bulk run resumable,
        # since an already-processed observation is simply one
        # that already has a row here.
        # -------------------------------------------------

        det = self.dets[0]

        prefix = det.__class__.__name__.lower()

        cur.execute(f"""

        CREATE TABLE IF NOT EXISTS orbits (

            orbit int,
            obsid text,
            data_path text,
            lc_path text,
            starttime real,
            endtime real,
            saa_windows text,
            good_windows text,
            {prefix}_time_bins text,
            {prefix}_energy_bins text,
            {prefix}_good_quadrants text,
            tag text,
            PRIMARY KEY(obsid, orbit)

        )

        """)

        def as_str(seq):
            return "[" + ",".join(str(x) for x in seq) + "]"

        cur.execute(f"""

        INSERT OR IGNORE INTO orbits
        (orbit, obsid, data_path, lc_path, starttime, endtime,
         saa_windows, good_windows,
         {prefix}_time_bins, {prefix}_energy_bins,
         {prefix}_good_quadrants)
        VALUES (?,?,?,?,?,?,?,?,?,?,?)

        """, (

            self.orbit,
            self.obsid,
            self.data_dir,
            self.result_dir,
            float(self.starttime),
            float(self.endtime),
            as_str(f"({a},{b})" for a, b in
                   zip(self.saa_start, self.saa_end)),
            as_str(f"({a},{b})" for a, b in
                   zip(self.split_start, self.split_end)),
            as_str(det.time_bins),
            as_str(det.energy_bands.keys()),
            as_str(det.quadrants),

        ))

        conn.commit()

        # =================================================
        # EVENTS TABLE
        # =================================================

        # -------------------------------------------------
        # EVENTS
        #
        # Column names, types, order and primary key follow CIFT's
        # {detector}_events table (Orbit.store_in_table) exactly, so that
        # a POLIX database can be queried with the same SQL as a CZTI one.
        #
        # Two columns were previously absent and are now populated:
        #   triggertime_isot -- UTC of the trigger
        #   algorithm        -- 'N', 'T', 'S' or 'C', as CIFT stores it
        #                       (the second character of the event id)
        #
        # The column formerly called 'detector' always held the ORBIT
        # label, never a detector; it is named 'orbit' here as in CIFT.
        # The detector is recoverable from character 3 of the event id.
        # -------------------------------------------------

        cur.execute("""

        CREATE TABLE IF NOT EXISTS polix_events (

            eventid text,
            triggertime real,
            triggertime_isot text,
            algorithm text,
            orbit int,
            time_bin real,
            total_significance real,
            band_significances text,
            det_quads text,
            bad_quads text,
            peak_maps text,
            PRIMARY KEY(eventid, time_bin)

        )

        """)

        for ev in self.events:

            cur.execute("""

            INSERT OR IGNORE INTO polix_events
            (eventid, triggertime, triggertime_isot, algorithm, orbit,
             time_bin, total_significance, band_significances,
             det_quads, bad_quads, peak_maps)
            VALUES (?,?,?,?,?,?,?,?,?,?,?)

            """, (

                ev["eventid"],
                ev["triggertime"],
                self.mission_to_isot(ev["triggertime"]),
                ev["eventid"][1],
                ev["orbit"],
                ev["time_bin"],
                ev["total_significance"],
                ev["band_significances"],
                ev["det_quads"],
                ev["bad_quads"],
                ev["peak_maps"]

            ))

        # =================================================
        # SUPEREVENTS TABLE
        # =================================================

        cur.execute("""

        CREATE TABLE IF NOT EXISTS superevents (

            super_eventid text,

            triggertime real,

            num_events integer,

            orbit text,

            orbit_path text,

            triggertime_isot text,

            coincidences text,

            tag text,

            status text,

            czt_t90 REAL,

            veto_t90 REAL,

            czt_t05 REAL,

            czt_t95 REAL,

            czt_pre REAL,

            czt_post REAL,

            czt_total_counts integer,

            czt_peak_rate REAL,

            czt_background_rate REAL,

            czt_t90_rejection_fraction REAL,

            czt_quadrants_used TEXT,

            czt_time_of_peak_rate text,

            veto_t05 REAL,

            veto_t95 REAL,

            veto_pre REAL,

            veto_post REAL,

            veto_total_counts integer,

            veto_peak_rate REAL,

            veto_background_rate REAL,

            veto_t90_rejection_fraction REAL,

            veto_quadrants_used TEXT,

            veto_time_of_peak_rate text,

            time_since_saa real,

            time_to_saa real,

            link_to_products text,

            PRIMARY KEY (super_eventid)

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

                    999999.0,    # time_to_saa

                    ""           # link_to_products

                ]

            cur.execute("""

            INSERT OR IGNORE INTO superevents
            VALUES (
                ?,?,?,?,?,?,?,?,?,?,
                ?,?,?,?,?,?,?,?,?,?,
                ?,?,?,?,?,?,?,?,?,?,
                ?,?,?,?
            )

            """, tuple(se))

        # =================================================
        # EVENT MAP
        # =================================================

        cur.execute("""

        CREATE TABLE IF NOT EXISTS event_map (

            eventid text,

            super_eventid text,

            PRIMARY KEY (eventid),

            FOREIGN KEY (super_eventid) REFERENCES superevents

        )

        """)

        for row in self.event_map:

            cur.execute("""

            INSERT OR IGNORE INTO event_map
            VALUES (?,?)

            """, tuple(row))

        conn.commit()

        conn.close()

        print(
            f"Database written → {self.db}"
        )

        # Completes the state sequence Orbit maintains
        # (INITIALIZED -> BINNED -> DETRENDED -> SUPEREVENTS -> STORED).
        self.status = ORB_STATUS.STORED