from Orbit import Orbit
from Detectors.CZT import CZT
from Detectors.Veto import Veto
from T90 import T90
import yaml
import subprocess as subp
import numpy as np
from astropy.io import fits
import astropy.units as u
from astropy.time import Time, TimeDelta
from astropy.stats import sigma_clipped_stats
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.ticker import MultipleLocator, AutoMinorLocator
from matplotlib.axes import Axes
from astrosat_time import astrosat_to_isot, isot_to_astrosat

# import math
import glob
import os

# from astropy.table import Table
# from http.server import SimpleHTTPRequestHandler, HTTPServer
from utils import str_to_list

# import logging
import re
from pdf2image import convert_from_path
import shutil
from bs4 import BeautifulSoup
from typing import TYPE_CHECKING
import pandas as pd
import sqlite3

from Orbit import ORB_STATUS
from Lightcurve import LC_STATUS

if TYPE_CHECKING:
    from Detectors import Detector
    from pandas import DataFrame
    from Lightcurve import Lightcurve
    from logging import Logger


quads = ["A", "B", "C", "D", "S"]
config_file = os.path.dirname(__file__) + "/config.yaml"


# Formatting function
def format_axis(
    axis: Axes,
    xlabel=None,
    ylabel=None,
    xscale=None,
    xminor=None,
    yminor=None,
    xticks_fontsize="x-small",
    yticks_fontsize="x-small",
    tmin=None,
    tmax=None,
    tmark=None,
    ylow=None,
    yupper=None,
    legend=False,
    xtickposition=None,
    ytickposition=None,
):

    # Set axis limits if provided
    axis.set_xlim(tmin, tmax) if tmin and tmax else None
    axis.set_ylim(ylow, yupper) if ylow and yupper else None

    # Minor ticks
    if xminor:
        axis.xaxis.set_minor_locator(xminor)
    if yminor:
        axis.yaxis.set_minor_locator(yminor)

    # Axis scaling and formatting
    (
        axis.ticklabel_format(style="plain", axis="x")
        if axis.get_xscale() == "linear"
        else None
    )
    (
        axis.ticklabel_format(style="plain", axis="y")
        if axis.get_yscale() == "linear"
        else None
    )
    axis.xaxis.get_offset_text().set_size("x-small")  # type: ignore

    # Set ticks font sizes
    plt.xticks(fontsize=xticks_fontsize or "medium")
    plt.yticks(fontsize=yticks_fontsize or "medium")

    # Axis labels and scale
    if xscale:
        axis.set_xscale(xscale)
    if xlabel:
        axis.set_xlabel(xlabel, color="black", fontsize="small")
    if ylabel:
        axis.set_ylabel(ylabel, color="black", fontsize="small")

    # Tick positions
    if xtickposition:
        axis.xaxis.set_ticks_position(xtickposition)
    if ytickposition:
        axis.yaxis.set_ticks_position(ytickposition)
    axis.grid(alpha=0.3)
    if tmark:
        axis.axvline(
            tmark[0],
            color="black",
            alpha=0.8,
            lw=0.8,
            linestyle="dashed",
            label="Marked times",
        )
        axis.axvline(
            tmark[1],
            color="black",
            alpha=0.8,
            lw=0.8,
            linestyle="dashed",
            label="Marked times",
        )
    if legend:
        handles, labels = axis.get_legend_handles_labels()
        if labels:
            axis.legend(fontsize="x-small", handlelength=1, framealpha=0.5)


class SuperEvent:

    def __init__(
        self,
        orbit_ob: Orbit,
        logger: "Logger",
        eventid: str,
        triggertime: float,
        num_events: int,
        orbit: str,
        orbit_path: str,
        triggertime_isot: str,
        coinc: str,
    ) -> None:

        with open(config_file, "r") as f:
            self.config = yaml.safe_load(f)

        self.orbit = orbit_ob
        self.logger = logger
        self.interface_dir: str = self.config["interface_dir"]
        self.czt_emin: int = self.config["czt_emin"]
        self.czt_emax: int = self.config["czt_emax"]
        self.czt_ebin: int = self.config["czt_ebin"]
        self.veto_emin: int = self.config["veto_emin"]
        self.veto_emax: int = self.config["veto_emax"]
        self.veto_ebin: int = self.config["veto_ebin"]
        self.czt_eband: int = self.config["czt_eband"]
        self.veto_eband: int = self.config["veto_eband"]
        self.triggered_data_dir: str = self.config["triggered_data_dir"]
        self.t90_czti = np.nan
        self.t90_veto = np.nan
        self.czt = CZT(self.config, self.logger)
        self.veto = Veto(self.config, self.logger)
        self.eventid = eventid
        self.triggertime = triggertime
        self.num_events = num_events
        self.triggertime_isot = triggertime_isot
        self.coincidence = coinc
        try:
            self.time_since_saa = (
                triggertime
                - [i for i in self.orbit.saa_end if i < triggertime][-1]
                + self.config["SAA_buffer_time"]
            )
        except IndexError:
            self.time_since_saa = triggertime - self.orbit.starttime
        try:
            self.time_to_saa = (
                [i for i in self.orbit.saa_start if i > triggertime][0]
                - triggertime
                + self.config["SAA_buffer_time"]
            )
        except IndexError:
            self.time_to_saa = self.orbit.endtime - triggertime
            
        os.makedirs(f"{self.orbit.result_dir}/events/{self.eventid}", exist_ok=True)
        assert self.orbit.orbit == orbit

        # -------------------------------------------------
        # This was temporarily hardcoded to 0 while POLIXOrbit
        # had a single split. POLIXOrbit.find_split() now
        # implements the same contract as Orbit.find_split(),
        # so the original CIFT logic is restored -- hardcoding
        # 0 would pick the wrong window for both POLIX and CZTI.
        # -------------------------------------------------
        self.split = self.orbit.find_split(self.triggertime)

        if self.split == -1:
            raise ValueError(
                f"Triggertime {self.triggertime} is not within non-SAA region of the orbit {self.orbit.orbit}."
            )

        self.get_all_events()
        self.sort_triggers()

    def astrosat_to_isot(self):
        time0 = "2010-01-01T00:00:00"
        t0 = Time(time0, format="isot", scale="utc")
        time = float(self.triggertime)
        dt = TimeDelta(time, format="sec")
        t = t0 + dt

        # Round the fractional seconds to one decimal place
        isot_str = t.isot.split(".")
        if len(isot_str) > 1:
            rounded_fraction = round(float("0." + isot_str[1]), 1)
            self.triggertime_utc = f"{isot_str[0]}.{str(rounded_fraction)[2:]}"
        else:
            self.triggertime_utc = isot_str[0]

        return self.triggertime_utc

    def get_all_events(self):
        con = sqlite3.connect(self.orbit.db, timeout=20)
        cur = con.cursor()
        self.events: dict[str, "DataFrame"] = {}
        for det in self.orbit.dets:
            cur.execute(
                f"SELECT * FROM {det.__class__.__name__.lower()}_events NATURAL JOIN event_map WHERE super_eventid = ?",
                (self.eventid,),
            )
            self.events[det.id] = pd.DataFrame(cur.fetchall())
            self.events[det.id].rename(
                columns={i: col[0] for i, col in enumerate(cur.description)},
                inplace=True,
            )

        con.commit()
        cur.close()
        con.close()

    def sort_triggers(self):
        self.triggers: dict[str, list[tuple[float, float]]] = {
            det.id: [] for det in self.orbit.dets
        }
        for det in self.orbit.dets:
            for i, tbin in enumerate(reversed(det.time_bins)):
                if self.events[det.id].empty:
                    if i == 0:
                        self.triggers[det.id].append(
                            (self.triggertime, self.triggertime)
                        )
                    else:
                        self.triggers[det.id].append(self.triggers[det.id][-1])
                else:
                    all_triggers = self.events[det.id].loc[
                        self.events[det.id]["time_bin"] == tbin
                    ]["triggertime"]
                    if all_triggers.empty:
                        if i == 0:
                            self.triggers[det.id].append(
                                (self.triggertime, self.triggertime)
                            )
                        else:
                            self.triggers[det.id].append(self.triggers[det.id][-1])
                    else:
                        self.triggers[det.id].append(
                            (all_triggers.min(), all_triggers.max())
                        )
            self.triggers[det.id] = list(reversed(self.triggers[det.id]))

    def calculate_hists_and_lcs(self, hist, tbin):
        """
        Calculate the sigma clipped statistics and lightcurves for the given histogram.
        """

        stats = np.apply_along_axis(sigma_clipped_stats, 0, hist, sigma=3.0, maxiters=3)
        medians = stats[1]
        sigmas = stats[2]
        sigmas[sigmas == 0] = 1.0
        hist_sub = hist - medians
        hist_norm = hist_sub / sigmas

        lc_sub = np.nansum(hist_sub, axis=1) / tbin
        lc_norm = np.nansum(hist_norm, axis=1) / tbin

        return sigmas, medians, hist_sub, hist_norm, lc_sub, lc_norm

    def make_spectrogram_page(
        self,
        hist,
        triggers,
        time_arr,
        ebin_arr,
        tbin,
        ebin,
        quad,
        plotfile,
        unit="Counts",
        specscale="linear",
    ):

        lc = np.nansum(hist, axis=1) / tbin
        spec = np.nansum(hist, axis=0) / ebin
        tmin, tmax = time_arr[0], time_arr[-1]
        emin, emax = ebin_arr[0], ebin_arr[-1]

        # Set up figure and layout
        fig1 = plt.figure()
        gs = gridspec.GridSpec(
            2, 2, width_ratios=[3, 1], height_ratios=[2, 1], hspace=0.2, wspace=0.05
        )
        fig1.suptitle("Quadrant " + quads[quad])

        # Energy-time plot
        ax_et = fig1.add_subplot(gs[0])
        ax_et.imshow(
            np.transpose(hist),
            extent=(tmin, tmax, emin, emax),
            origin="lower",
            aspect="auto",
        )
        ax_et.set_ylabel("Energy (keV)", color="black", fontsize="small")
        ax_et.xaxis.set_label_position("top")
        for y_start, offset in [(emax, 15), (emin, -15)]:
            ax_et.annotate(
                "",
                fontsize="xx-small",
                xy=(float(triggers[0]), y_start),
                xytext=(float(triggers[0]), y_start + offset),
                arrowprops=dict(facecolor="black", shrink=0.001),
            )
        format_axis(
            ax_et,
            tmark=triggers,
            ylow=emin,
            yupper=emax,
            yminor=AutoMinorLocator(5),
            xminor=MultipleLocator(tbin * 2.5),
        )

        # Energy spectrum plot
        ax_e = fig1.add_subplot(gs[1])
        # eplot = 0.5 * (ebins[1:] + ebins[:-1])
        eplot = 0.5 * (ebin_arr[1:] + ebin_arr[:-1])
        ax_e.plot(spec, eplot, "-", fillstyle="none", lw=1, color="black")
        format_axis(
            ax_e,
            xscale=specscale,
            ylow=emin,
            yupper=emax,
            xtickposition="top",
            ytickposition="right",
            xlabel=f"{unit}/keV",
            yminor=AutoMinorLocator(5),
        )

        # Lightcurve (time) plot
        ax_t = fig1.add_subplot(gs[2])
        # tplot = 0.5 * (times[1:] + times[:-1])
        # ax_t.plot(tplot, lc[1:] if veto == "yes" else lc, lw=1, color="black")
        tplot = 0.5 * (time_arr[1:] + time_arr[:-1])
        ax_t.plot(tplot, lc, lw=1, color="black")
        ylims = ax_t.get_ylim()
        format_axis(
            ax_t,
            xlabel="Time (sec)",
            ylabel=f"{unit}/sec",
            tmark=triggers,
            ylow=ylims[0],
            yupper=ylims[1] + 0.30 * (ylims[1] - ylims[0]),
            tmin=tmin,
            tmax=tmax,
            legend=True,
            xminor=MultipleLocator(tbin * 2.5),
            yminor=AutoMinorLocator(5),
        )

        # Count rate histogram
        ax_stats = fig1.add_subplot(gs[3])
        lc_stats = np.histogram(lc, bins=np.linspace(ylims[0], ylims[1], 20))
        plot_ticks = 0.5 * (lc_stats[1][1:] + lc_stats[1][:-1])
        ax_stats.plot(lc_stats[0], plot_ticks, lw=1, color="black")
        format_axis(
            ax_stats,
            xlabel="Number of bins",
            yminor=AutoMinorLocator(5),
            xminor=AutoMinorLocator(5),
            ytickposition="right",
        )

        # Save plot

        plotfile.savefig()
        plt.close("all")

    def make_lightcurve_page(
        self, lc_sub, lc_norm, triggers, time_arr, tbin, quad, plotfile
    ):

        tmin, tmax = time_arr[0], time_arr[-1]

        fig = plt.figure()
        gs = gridspec.GridSpec(2, 1, height_ratios=[2, 1], hspace=0.2)
        ax_top = fig.add_subplot(gs[0])
        ax_top.set_title(f"Lightcurves: Quadrant {quads[quad]}")

        tplot = 0.5 * (time_arr[1:] + time_arr[:-1])  # Time bins midpoints
        ax_top.plot(tplot, lc_sub, label="Median spectrum subtracted lightcurve")
        ax_top.set_ylabel("Counts/sec", color="black")

        ylims = ax_top.get_ylim()
        yupper = ylims[1] + 0.20 * (ylims[1] - ylims[0])

        format_axis(
            ax_top,
            tmark=triggers,
            ylabel="Counts/sec",
            ylow=ylims[0],
            yupper=yupper,
            tmin=tmin,
            tmax=tmax,
            xminor=MultipleLocator(tbin * 2.5),
            yminor=AutoMinorLocator(5),
            legend=True,
        )
        # Bottom plot
        ax_bottom = plt.subplot(gs[1])
        ax_bottom.plot(
            tplot, lc_norm, label="Mean spectrum subtracted + normalized lightcurve"
        )
        ax_bottom.set_xlabel("Time (sec)", color="black")
        ax_bottom.set_ylabel("Significance")
        ylims = ax_bottom.get_ylim()
        yupper = ylims[1] + 0.40 * (ylims[1] - ylims[0])
        format_axis(
            ax_bottom,
            tmark=triggers,
            ylabel="Significance",
            xlabel="Time(sec)",
            ylow=ylims[0],
            yupper=yupper,
            tmin=tmin,
            tmax=tmax,
            xminor=MultipleLocator(tbin * 2.5),
            yminor=AutoMinorLocator(5),
            legend=True,
        )

        plotfile.savefig()
        plt.close("all")

    def make_quad_lc_page(
        self, quad_lc_arrs, triggers, time_arr, tbin, outfile, det, plotfile
    ):
        fig = plt.figure()
        tplot = 0.5 * (time_arr[1:] + time_arr[:-1])
        for quad, quadname in enumerate(quads):
            if quad == 4:
                continue
            # plot all 4 lightcurves on a single plot
            plt.plot(tplot, quad_lc_arrs[quad], alpha=0.8, label=quadname)
            plt.ylabel("Counts/sec")
            plt.xlabel("Time (sec)")

        plt.legend(fontsize="small", handlelength=0.5, labelspacing=0.2, ncols=2)
        plt.title(f"{tbin}s {det.__class__.__name__} LC")
        plt.axvline(
            triggers[0],
            color="black",
            alpha=0.8,
            lw=0.8,
            linestyle="dashed",
            label="Marked times",
        )
        plt.axvline(
            triggers[1],
            color="black",
            alpha=0.8,
            lw=0.8,
            linestyle="dashed",
            label="Marked times",
        )

        plotfile.savefig()
        fig.set_size_inches(6, 5)
        fig.set_dpi(120)
        plt.savefig(outfile + ".png")
        plt.close("all")

    def get_spectrogram(self, frb=False, triggered_search=False) -> None:

        for det in self.orbit.dets:

            time_arrs, quad_ebin_arrs, hists = det.get_binned_hist(
                self.orbit, self.triggers[det.id]
            )

            for i, _ in enumerate(det.time_bins):
                if frb and i < len(det.time_bins) and det.time_bins[i] >= 1.0:
                    continue
                continue

            for i, (tbin, time_arr, quad_hists, triggers) in enumerate(
                zip(det.time_bins, time_arrs, hists, self.triggers[det.id])
            ):

                if triggered_search:
                    self.triggertime_utc = self.astrosat_to_isot()
                    t = Time(self.triggertime_utc, format="isot", scale="utc")
                    formatted_time = t.strftime("%Y%m%dT%H%M%S")
                    year = str(self.triggertime_utc).split("-")[0]
                    os.makedirs(
                        f"{self.triggered_data_dir}/{year}/ET{formatted_time}/products",
                        exist_ok=True,
                    )
                    outfile = f"{self.triggered_data_dir}/{year}/ET{formatted_time}/products/{self.eventid}_{det.id}_{tbin}s"
                else:
                    outfile = f"{self.orbit.result_dir}/events/{self.eventid}/{self.eventid}_{det.id}_{tbin}s"
                plotfile = PdfPages(f"{outfile}_lightcurves.pdf")

                quad_lcs = [np.sum(hist, axis=1) / tbin for hist in quad_hists]

                self.make_quad_lc_page(
                    quad_lcs, triggers, time_arr, tbin, outfile, det, plotfile
                )

                for quad in range(4):

                    sigmas, medians, hist_sub, hist_norm, lc_sub, lc_norm = (
                        self.calculate_hists_and_lcs(quad_hists[quad], tbin)
                    )

                    self.make_spectrogram_page(
                        quad_hists[quad],
                        triggers,
                        time_arr,
                        quad_ebin_arrs[quad],
                        tbin,
                        self.czt_ebin,
                        quad,
                        plotfile,
                    )
                    self.make_spectrogram_page(
                        hist_sub,
                        triggers,
                        time_arr,
                        quad_ebin_arrs[quad],
                        tbin,
                        self.czt_ebin,
                        quad,
                        plotfile,
                    )
                    self.make_spectrogram_page(
                        hist_norm,
                        triggers,
                        time_arr,
                        quad_ebin_arrs[quad],
                        tbin,
                        self.czt_ebin,
                        quad,
                        plotfile,
                    )
                    self.make_lightcurve_page(
                        lc_sub, lc_norm, triggers, time_arr, tbin, quad, plotfile
                    )

                plotfile.close()

    def get_lcs_and_bad_quads(self):

        if self.orbit.status == ORB_STATUS.INITIALIZED:
            self.orbit.bin_and_store_data()

            assert self.orbit.status == ORB_STATUS.BINNED

        if self.orbit.status == ORB_STATUS.BINNED:
            self.orbit.detrend_lcs()

            assert self.orbit.status == ORB_STATUS.DETRENDED

        self.lc: dict[tuple[str, float], "Lightcurve"] = {}
        self.bad_quads: dict[tuple[str, float], list[int]] = {}

        for i, det in enumerate(self.orbit.dets):
            eband = self.czt_eband if det.id == "Z" else self.veto_eband

            for j, tbin in enumerate(det.time_bins):

                orbit_lc = self.orbit.lc[i][self.split][tbin, eband]

                if self.triggers[det.id][j][0] >= orbit_lc.time[-1]:
                    self.logger.debug(
                        f"Trigger time {self.triggers[det.id][j][0]} is out of bounds for {det.id} and {tbin}."
                    )
                    bad_quads = ["A", "B", "C", "D"]

                else:
                    _, _, bad_quads = orbit_lc.get_stats(
                        np.where(orbit_lc.time >= self.triggers[det.id][j][0])[0][0]
                    )
                    print(f"Bad quads for {det.id} and {tbin} - {bad_quads}")

                self.bad_quads[det.id, tbin] = list(
                    filter(lambda quad: quads[quad] in bad_quads, range(4))
                )

                self.lc[(det.id, tbin)] = orbit_lc.remove_bad_quads(
                    self.bad_quads[det.id, tbin]
                )

                assert self.lc[(det.id, tbin)].status == LC_STATUS.DETRENDED

                self.logger.info(
                    f"Bad quads for {det.id} and {tbin} - {self.bad_quads[det.id, tbin]}"
                )

    def compute_gstart_gstop(self):
        """
        Compute the gstart and gstop values for CZTI and Veto detectors.
        mask is the time range from 5 seconds*binning before the trigger time to 10 seconds*binning after the trigger time.
        gstart is the time where the cumulative sum of the masked background subtracted rates is 5% of the total sum.
        gstop is the time where the cumulative sum of the masked background subtracted rates is 90% of the total sum.
        """
        self.gstart_gstop: dict[tuple[str, float], tuple[float, float]] = {}

        for i, det in enumerate(self.orbit.dets):
            for j, tbin in enumerate(det.time_bins):

                lc = self.lc[det.id, tbin]

                # A change that has occurred due to reusing LC object, the lc that we use
                # has changed from the sum of detrended quadrants to
                # detrended lc of the sum of qudrants
                # mask = (lc.time > self.triggertime - 5 * tbin) & (lc.time < self.triggertime + 10 * tbin) & (lc.mask[-1] == False)
                mask = (
                    (lc.time > self.triggers[det.id][j][0] - 5 * tbin)
                    & (lc.time < self.triggers[det.id][j][1] + 10 * tbin)
                    & (lc.mask[-1] == False)
                )
                detrended = lc.detrended[-1][mask]
                times = lc.time[mask]

                detrended_cumsum = np.cumsum(detrended, axis=0)
                print(f"Detrended cumsum : {detrended_cumsum} {tbin}")

                if len(detrended_cumsum) == 0:
                    self.logger.info(f"Length of detrended cumsum array is 0")
                    self.gstart_gstop[(det.id, tbin)] = (np.nan, np.nan)
                    continue

                min_cumsum = np.min(detrended_cumsum)
                max_cumsum = np.max(detrended_cumsum)

                if len(mask) < 2 or min_cumsum == max_cumsum:

                    self.logger.info(f"Not enough good data for {det.id} and {tbin}.")
                    self.gstart_gstop[(det.id, tbin)] = (np.nan, np.nan)
                    continue

                norm_cumsum = (detrended_cumsum - min_cumsum) / (
                    max_cumsum - min_cumsum
                )

                # Why the discrimination
                # gstops = times[norm_cumsum > 0.9]
                gstops = times[norm_cumsum > 0.95]
                gstarts = times[norm_cumsum < 0.05]

                if len(gstarts) == 0 or len(gstops) == 0 or gstarts[0] > gstops[0]:

                    self.logger.info(
                        f"Unable to find gstart and gstop for {det.id} and {tbin}."
                    )
                    self.gstart_gstop[(det.id, tbin)] = (np.nan, np.nan)
                    continue

                gstart = gstarts[-1]
                gstop = gstops[0]
                self.gstart_gstop[(det.id, tbin)] = (gstart, gstop)

    def compute_tbin(self):
        """
        Compute the ideal time binning for CZTI and Veto detectors.
        The ideal time binning is the time
            os.makedirs(f'{output_dir}/t90results/{triggerbinning with the highest SNR.
        The SNR is computed as the mean of the masked background subtracted rates divided by the clipped standard deviation of the aggregated background subtract
        rates.
        Both CZTI and Veto detectors have their own ideal time binning.
        """

        self.ideal_tbins: dict[str, tuple[float, float]] = {}
        for i, det in enumerate(self.orbit.dets):

            snr_list = []

            for j, tbin in enumerate(det.time_bins):

                lc = self.lc[det.id, tbin]

                signal_mask = (
                    (lc.time > self.triggers[det.id][j][0] - 5 * tbin)
                    & (lc.time < self.triggers[det.id][j][1] + 10 * tbin)
                    & (lc.mask[-1] == False)
                )
                signal = np.mean(lc.detrended[-1][signal_mask])

                noise_mask = (
                    (lc.time > self.triggers[det.id][j][0] - 20)
                    & (lc.time < self.triggers[det.id][j][1] + 100)
                    & (lc.mask[-1] == False)
                    & (~signal_mask)
                )

                _, _, clipped_std = sigma_clipped_stats(
                    lc.detrended[-1], mask=noise_mask
                )

                if clipped_std == 0:
                    snr_list.append(-np.inf)

                else:
                    snr_list.append(signal / clipped_std)

                self.logger.info(
                    f"Signal to noise ratio for {det.id} and {tbin} is {snr_list[-1]}"
                )

            ideal_tbin_ind = np.argmax(snr_list)
            neighbour_tbin_ind = (
                ideal_tbin_ind - 1 if ideal_tbin_ind > 0 else ideal_tbin_ind + 1
            )

            ideal_tbin = det.time_bins[ideal_tbin_ind]
            if snr_list[ideal_tbin_ind] < 0:
                ideal_tbin = 0

            neighbour_tbin = det.time_bins[neighbour_tbin_ind]
            if snr_list[neighbour_tbin_ind] < 0:
                neighbour_tbin = 0

            self.ideal_tbins[det.id] = (ideal_tbin, neighbour_tbin)

    def get_t90(self, triggered_search=False) -> None:
        """
        Get the T90 values for CZTI and Veto detectors.
        T90 is calculated for the ideal time binning and the time binning before or after the ideal time binning.
        """

        self.get_lcs_and_bad_quads()
        self.compute_gstart_gstop()
        self.compute_tbin()

        self.best_t90_stats = {}
        self.best_t90_out_txt = {}

        for det in self.orbit.dets:
            best_stats = None
            best_out_txt = None
            min_rejection_frac = float("inf")
            for tbin in self.ideal_tbins[det.id]:

                if tbin == 0:
                    self.logger.info(f"SNR is negative. Skipping command execution.")
                    continue

                gstart, gstop = self.gstart_gstop[det.id, tbin]

                if np.isnan(gstart) or np.isnan(gstop):
                    self.logger.info(
                        f"Error: gstart or gstop is NaN. Skipping command execution."
                    )
                    continue

                # Why exactly this buffer?
                buffer = max(0.5, 2 * tbin)
                gstart -= buffer
                gstop += buffer

                quad_sel = " ".join([f"{i}" for i in self.bad_quads[det.id, tbin]])
                is_veto = "--veto" if det.id == "V" else ""

                # Is the pre-interval and post-interval to be calculated from the ideal tbin or the respective tbin
                # pre_interval = 10 * tbin
                # post_interval = 20 * tbin
                # run_t90_cmd = f"python {os.path.dirname(__file__)/run_t90.py {self.triggertime} {tbin} {pre_interval} {post_interval} --gstart {gstart} --gstop {gstop} --dir {self.orbit.result_dir}/ --filename_string {self.orbit.orbit} {is_veto} {quad_sel} 2>/dev/null"

                # Here it is calculated from the respective tbin
                # Thus, I have decided pre to be 20*tbin for symmetry

                # Hotfix for t90 sampling
                # tmin should be                trigger[0] - 20*bin and
                # tmax should be                trigger[1] + 20*bin
                # but they are calculated as    triggertime - 20*bin
                # and                           triggertime + 20*bin
                # So add offset to pre of       triggertime - trigger[0] to pre
                # and add offset to post of     trigger[1] - triggertime to post

                tbin_ind = det.time_bins.index(tbin)
                pre_interval = (
                    20 * tbin + self.triggertime - self.triggers[det.id][tbin_ind][0]
                )
                post_interval = (
                    20 * tbin + self.triggers[det.id][tbin_ind][1] - self.triggertime
                )

                t90_ob = T90(triggertime=self.triggertime, config=self.config)
                # run_t90_cmd = f"python {os.path.dirname(__file__)}/run_t90.py {self.triggertime} {tbin} {pre_interval} {post_interval} --gstart {gstart} --gstop {gstop} --dir {self.orbit.result_dir}/ --filename_string {self.orbit.orbit} {is_veto} {quad_sel} 2>/dev/null"
                if triggered_search:
                    self.triggertime_utc = self.astrosat_to_isot()
                    t = Time(self.triggertime_utc, format="isot", scale="utc")
                    formatted_time = t.strftime("%Y%m%dT%H%M%S")
                    year = str(self.triggertime_utc).split("-")[0]
                    output_dir = f"{self.triggered_data_dir}/{year}/ET{formatted_time}"
                    stats, out_txt = t90_ob.call_t90_stats(
                        triggertime=self.triggertime,
                        tbin=tbin,
                        czt_eband=self.czt_eband,
                        veto_eband=self.veto_eband,
                        pre_interval=pre_interval,
                        post_interval=post_interval,
                        gstart=gstart,
                        gstop=gstop,
                        is_veto=is_veto,
                        dir=self.orbit.result_dir,
                        output_dir=output_dir,
                        filename_string=self.orbit.orbit,
                        exclude=quad_sel,
                        n_runs=1000,
                    )
                else:
                    stats, out_txt = t90_ob.call_t90_stats(
                        triggertime=self.triggertime,
                        tbin=tbin,
                        czt_eband=self.czt_eband,
                        veto_eband=self.veto_eband,
                        pre_interval=pre_interval,
                        post_interval=post_interval,
                        gstart=gstart,
                        gstop=gstop,
                        is_veto=is_veto,
                        dir=self.orbit.result_dir,
                        output_dir=self.orbit.result_dir,
                        filename_string=self.orbit.orbit,
                        exclude=quad_sel,
                        n_runs=1000,
                    )

                # Check for NaN T90 and skip
                if np.isnan(stats.get("t90", np.nan)) or stats.get("t90") < 0:
                    self.logger.info(
                        f"T90 is NaN or negative for detector {det.id} at tbin {tbin}. Skipping."
                    )
                    continue

                rejection_frac = stats.get(
                    "Fraction of T90 measurements rejected", float("inf")
                )

                if rejection_frac < min_rejection_frac:
                    min_rejection_frac = rejection_frac
                    best_stats = stats
                    best_out_txt = out_txt

            # Add protective assignment
            if best_stats is not None:
                self.best_t90_stats[det.id] = best_stats
                self.best_t90_out_txt[det.id] = best_out_txt
                self.logger.info(
                    f"Best T90 stats found for detector {det.id} with {min_rejection_frac:.1f}% rejection."
                )
                self.logger.debug(f"Stored best_t90_stats[{det.id}]: {best_stats}")
            else:
                self.logger.warning(f"No valid T90 stats found for detector {det.id}.")
                if det.id not in self.best_t90_stats:
                    self.best_t90_stats[det.id] = None
                    self.best_t90_out_txt[det.id] = None

        self.logger.info(f"Final best_t90_stats dict: {self.best_t90_stats}")
        return self.best_t90_out_txt, self.best_t90_stats

    def lcdata(self):
        self.czt_stats = self.best_t90_stats.get("Z", {})
        self.veto_stats = self.best_t90_stats.get("V", {})
        if self.czt_stats:
            offset = Time("2010-01-01") + 3 * u.s
            tt = self.triggertime
            tmax = self.czt_stats.get("tpeak")  # IMPLEMENT
            bkgone = self.czt_stats.get("bkg_rate")
            utc = tmax * u.s + offset
            bin = 0.002 if self.czti_t90 < 2.0 else 0.016
            output_dir = f"{self.interface_dir}/interface/{self.triggertime}"
            os.makedirs(output_dir, exist_ok=True)

            def day_of_year(utc_time):
                t = Time(utc_time)
                return t.datetime.timetuple().tm_yday

            def get_tle(utc_time):
                day = day_of_year(utc_time)
                year = utc.datetime.year
                self.logger.info(day)
                command = f"rsync -vzrutP cztipoc@192.168.11.37:/data2/czti/elements/as1_tle_{year}.{day:03d} {output_dir}/."
                self.logger.info(command)
                # try:
                call = subp.call(command, shell=True)
                self.logger.info(call)
                while call == 23:
                    day = day - 1
                    command = f"rsync -vzrutP cztipoc@192.168.11.37:/data2/czti/elements/as1_tle_{year}.{day:03d} {output_dir}/."
                    self.logger.info(command)
                    call = subp.call(command, shell=True)

            get_tle(utc)

            lower = 20
            higher = 50

            command_for_lc = f"python {os.path.dirname(__file__)}/make_lc_at_time.py --bins {bin} --mkf {self.orbit.mkf} --quadclean {self.orbit.quad_clean} --badpix {self.orbit.quad_badpix} --livetime {self.orbit.quad_livetime} --output {self.orbit.result_dir}/lcs/."
            self.logger.info(command_for_lc)
            subp.call(command_for_lc, shell=True)

            quads = self.czti_quadrants_used
            counts = []

            plt.figure(figsize=(10, 5))

            for i, quadnum in enumerate(
                quads
            ):  # Directly iterate over numerical quadrants
                lcs = glob.glob(
                    f"{self.orbit.result_dir}/lcs/lightcurve_{bin}s_Q{quadnum}.lc"
                )
                # self.logger.info(lcs)

                hdu = fits.open(f"{lcs[0]}")
                mask = (hdu[1].data["TIME"] > tmax - lower) & (
                    hdu[1].data["TIME"] < tmax + higher
                )
                counts.append(hdu[1].data["RATE"][mask] * bin)

            allcounts = np.vstack(np.array(counts)).sum(axis=0)
            plt.plot(
                hdu[1].data["TIME"][mask] - tmax, allcounts, color="k", label="Total"
            )

            plt.axvline(tmax - tmax, color="r", ls="--")
            plt.ylabel("Rate (counts/bin)")
            plt.xlabel(f"Time (s) from {utc.isot}")
            plt.title(f"{output_dir} CZT light curve binned at {bin} s")
            plt.legend()
            plt.tight_layout()
            plt.savefig(f"{output_dir}/{self.eventid}_CZT_Detection_{bin}.png", dpi=150)
            plt.show()

            lines = []
            line1 = f"'AstroSat-CZTI' '{utc.strftime('%d/%m/%y')}' {(utc - Time(utc.isot[:10])).to(u.s).value:.3f}"
            line2 = f"2.0000E+01 2.0000E+02"
            line3 = f"{bkgone*bin:.3f} {bin}"
            lines.append(line1)
            lines.append(line2)
            lines.append(line3)

            timearr = hdu[1].data["TIME"][mask] - tmax

            for i in range(len(timearr)):
                line4 = f"{timearr[i]:.3f} {allcounts[i]}"
                # self.logger.info(line4)
                lines.append(line4)

            with open(f"{output_dir}/{self.eventid}_CZT_{bin}.txt", "w") as file:
                for line in lines:
                    file.write(line + "\n")

            plt.figure(figsize=(10, 5))
            lower = 4
            higher = 4
            counts = []

            for i, quadnum in enumerate(
                quads
            ):  # Directly iterate over numerical quadrants
                lcs = glob.glob(
                    f"{self.orbit.result_dir}/lcs/lightcurve_{bin}s_Q{quadnum}.lc"
                )
                if not lcs:
                    self.logger.info(
                        f"Warning: No light curve file found for Q{quadnum}. Skipping..."
                    )
                    continue
                hdu = fits.open(f"{lcs[0]}")
                mask = (hdu[1].data["TIME"] > tmax - lower) & (
                    hdu[1].data["TIME"] < tmax + higher
                )
                counts.append(hdu[1].data["RATE"][mask] * bin)

            if counts:
                allcounts = np.vstack(np.array(counts)).sum(axis=0)
            else:
                self.logger.info(
                    "Warning: No valid data for light curve. Skipping plot generation."
                )
                return  # Exit function
            plt.plot(
                hdu[1].data["TIME"][mask] - tmax, allcounts, color="k", label="Total"
            )

            plt.axvline(tmax - tmax, color="r", ls="--")
            plt.ylabel("Rate (counts/bin)")
            plt.xlabel(f"Time (s) from {utc.isot}")
            plt.title(f"{self.eventid} CZT light curve binned at {bin} s")
            plt.legend()
            plt.tight_layout()
            plt.savefig(
                f"{output_dir}/{self.eventid}_zoomed_CZT_Detection_{bin}.png", dpi=150
            )
            plt.show()

    def extract_first_page(self, pdf_path, output_path):
        """Extracts the first page of a PDF and saves it as an image."""
        try:
            images = convert_from_path(pdf_path, first_page=1, last_page=1)
            if images:
                images[0].save(output_path, "PNG")
                return output_path
        except Exception as e:
            self.logger.info(f"Error converting PDF to image: {e}")
        return ""

    def generate_event_page(self):
        """Generates the event details HTML page for this superevent."""

        # Paths for the template and output event page
        template_path = f"{os.path.dirname(__file__)}/templates/template.html"
        interface_dir = f"{self.interface_dir}/interface/{self.triggertime}"
        event_page_path = f"{interface_dir}/event_{self.eventid}_details.html"

        # Ensure the directory exists
        os.makedirs(interface_dir, exist_ok=True)

        # Read the HTML template
        with open(template_path, "r") as template_file:
            template_html = template_file.read()

        # Determine the best bin to use
        bin_to_use_czti = (
            min(filter(None, [self.ideal_tbin_czti, self.second_tbin_czti]))
            if self.czt_result
            else None
        )
        bin_to_use_veto = (
            min(filter(None, [self.ideal_tbin_veto, self.second_tbin_veto]))
            if self.veto_result
            else None
        )

        # Get T90 PDF paths (if they exist)
        czti_pdf_path = getattr(self, "czt_t90_pdf", "")
        veto_pdf_path = getattr(self, "veto_t90_pdf", "")

        # Extract T90 images (filenames only)
        czti_image_filename = (
            f"event_{self.eventid}_czti_t90.png" if czti_pdf_path else ""
        )
        veto_image_filename = (
            f"event_{self.eventid}_veto_t90.png" if veto_pdf_path else ""
        )

        # Full paths for saving extracted images
        czti_image_path = (
            os.path.join(interface_dir, czti_image_filename) if czti_pdf_path else ""
        )
        veto_image_path = (
            os.path.join(interface_dir, veto_image_filename) if veto_pdf_path else ""
        )

        # Convert PDFs to images and save them
        if czti_pdf_path:
            self.extract_first_page(czti_pdf_path, czti_image_path)

        if veto_pdf_path:
            self.extract_first_page(veto_pdf_path, veto_image_path)

        self.logger.info(f"Saving CZTI T90 Image: {czti_image_path}")
        self.logger.info(f"Saving Veto T90 Image: {veto_image_path}")

        # Initialize spectrogram filenames as empty
        spectrogram_czti_filename = ""
        spectrogram_veto_filename = ""

        self.logger.info(f"Bin to use for CZTI: {bin_to_use_czti}")
        self.logger.info(f"Bin to use for Veto: {bin_to_use_veto}")

        # Copy spectrogram files only if a valid bin exists
        if bin_to_use_czti is not None:
            spectrogram_czti_filename = f"event_{self.eventid}_czti_spectrogram.png"
            spectrogram_czti_path = os.path.join(
                interface_dir, spectrogram_czti_filename
            )

            original_czti_path = f"{self.orbit.result_dir}/events/{self.eventid}/{self.eventid}_{bin_to_use_czti}_czt.png"
            if os.path.exists(original_czti_path):
                shutil.copy(original_czti_path, spectrogram_czti_path)
            else:
                self.logger.info(
                    f"Warning: CZTI spectrogram not found at {original_czti_path}"
                )
                spectrogram_czti_filename = ""

        if bin_to_use_veto is not None:
            spectrogram_veto_filename = f"event_{self.eventid}_veto_spectrogram.png"
            spectrogram_veto_path = os.path.join(
                interface_dir, spectrogram_veto_filename
            )

            original_veto_path = f"{self.orbit.result_dir}/events/{self.eventid}/{self.eventid}_{bin_to_use_veto}_veto.png"
            if os.path.exists(original_veto_path):
                shutil.copy(original_veto_path, spectrogram_veto_path)
            else:
                self.logger.info(
                    f"Warning: Veto spectrogram not found at {original_veto_path}"
                )
                spectrogram_veto_filename = ""

        if self.czt_result:
            tle_file_path = glob.glob(f"data/interface/{self.triggertime}/as1_tle_*")[0]
            tle_file = os.path.basename(tle_file_path)  # Extract just the filename

            # **Find the CZTI Lightcurve file**
            czt_binned_lc_path = glob.glob(
                f"data/interface/{self.triggertime}/{self.eventid}_CZT_Detection_*.png"
            )[0]
            czt_binned_lc = os.path.basename(
                czt_binned_lc_path
            )  # Extract just the filename

            lcdata_path = glob.glob(
                f"data/interface/{self.triggertime}/{self.eventid}_CZT_*.txt"
            )[0]
            lcdata = os.path.basename(lcdata_path)
        else:
            tle_file = ""
            czt_binned_lc = ""
            lcdata = ""

        # Replace placeholders in HTML
        filled_html = (
            template_html.replace("{eventid}", str(self.eventid))
            .replace("{triggertime_utc}", str(self.triggertime_utc))
            .replace(
                "{czti_t90}", str(getattr(self, "czti_t90", "No detection in CZT"))
            )
            .replace(
                "{veto_t90}", str(getattr(self, "veto_t90", "No detection in veto"))
            )
            .replace(
                "{czti_background_rate}",
                str(getattr(self, "czti_background_rate", "No detection in CZT")),
            )
            .replace(
                "{veto_background_rate}",
                str(getattr(self, "veto_background_rate", "No detection in veto")),
            )
            .replace(
                "{t90_rejection_fraction_czti}",
                str(
                    getattr(self, "czti_t90_rejection_fraction", "No detection in CZT")
                ),
            )
            .replace(
                "{t90_rejection_fraction_veto}",
                str(
                    getattr(self, "veto_t90_rejection_fraction", "No detection in veto")
                ),
            )
            .replace(
                "{quadrants_used_czti}",
                str(getattr(self, "czti_quadrants_used", "No detection in CZT")),
            )
            .replace(
                "{quadrants_used_veto}",
                str(getattr(self, "veto_quadrants_used", "No detection in veto")),
            )
            .replace(
                "{t90_czti_image}", czti_image_filename if czti_image_filename else ""
            )
            .replace(
                "{t90_veto_image}", veto_image_filename if veto_image_filename else ""
            )
            .replace(
                "{spectrogram_czti}",
                spectrogram_czti_filename if spectrogram_czti_filename else "",
            )
            .replace(
                "{spectrogram_veto}",
                spectrogram_veto_filename if spectrogram_veto_filename else "",
            )
            .replace("{czti_lc_file}", lcdata)
            .replace("{astro_tle}", tle_file)
            .replace("{czt_binned_lc}", czt_binned_lc)
        )

        # Function to remove entire <div> block if placeholder is empty
        def remove_empty_cards(html):
            """
            Removes:
            1. <div class="image-card">...</div> blocks if they contain an empty <img src="">.
            2. <a href="...">...</a> links if they have an empty href.
            """
            soup = BeautifulSoup(html, "html.parser")

            # Remove empty image-card divs
            for div in soup.find_all("div", class_="image-card"):
                img_tag = div.find("img")

                # If the <img> tag exists but has an empty or missing src, remove the div
                if img_tag and (not img_tag.get("src") or img_tag["src"].strip() == ""):
                    div.decompose()  # Remove the div from the soup

            # Remove <a> links with empty href
            for a_tag in soup.find_all("a"):
                if not a_tag.get("href") or a_tag["href"].strip() == "":
                    a_tag.decompose()  # Remove the <a> tag

            return str(soup)

        # Apply function to remove empty image cards
        filled_html = remove_empty_cards(filled_html)

        # Write the filled HTML to the event page
        with open(event_page_path, "w") as event_page_file:
            event_page_file.write(filled_html)

        self.logger.info(f"Event page generated successfully at {event_page_path}")

    def update_index(self):
        """Updates the index.html file with the new superevent details, ensuring no duplicate triggertime."""

        event_folder = f"{self.interface_dir}/interface/{self.triggertime}/"

        # Check if event folder exists
        if not os.path.exists(event_folder):
            self.logger.info(
                f"Event folder {event_folder} does not exist. Skipping index update."
            )
            return

        # Get a list of files in the event folder
        event_files = os.listdir(event_folder)

        # Check if any file contains "czt" or "veto" in its name
        czti_status = (
            "Detected"
            if any("czt" in file.lower() for file in event_files)
            else "Not Detected"
        )
        veto_status = (
            "Detected"
            if any("veto" in file.lower() for file in event_files)
            else "Not Detected"
        )

        # If both are "Not Detected", skip entry
        if czti_status == "Not Detected" and veto_status == "Not Detected":
            self.logger.info("No valid CZTI or VETO detections. Skipping index update.")
            return

        # Path to the index.html file
        index_path = f"{self.interface_dir}/index.html"

        # Read the existing index.html file
        with open(index_path, "r") as file:
            index_html = file.read()

        # Check if an entry with the same triggertime already exists
        if f"<td>{self.triggertime}</td>" in index_html:
            self.logger.info(
                f"Entry for triggertime {self.triggertime} already exists. Skipping duplicate."
            )
            return

        # Generate the event details page
        event_details_page = (
            f"interface/{self.triggertime}/event_{self.eventid}_details.html"
        )

        # Create a new row for the index table
        new_row = f"""
        <tr>
            <td><a href="{event_details_page}">{self.eventid}</a></td>
            <td>{self.triggertime_utc}</td>
            <td>{self.triggertime}</td>
            <td>{czti_status}</td>
            <td>{veto_status}</td>
        </tr>
        """

        self.logger.info(f"Generated new row: {new_row}")

        # Find the location of the </tbody> tag and insert the new row
        tbody_end_index = index_html.find("</tbody>")
        if tbody_end_index == -1:
            self.logger.info("Error: </tbody> tag not found in the index file.")
            return

        # Update the HTML with the new row
        updated_html = (
            index_html[:tbody_end_index] + new_row + index_html[tbody_end_index:]
        )

        # Write the updated HTML back to the index.html file
        with open(index_path, "w") as file:
            self.logger.info("Writing updated HTML to file...")
            file.write(updated_html)

        self.logger.info(f"Index updated successfully at {index_path}")
