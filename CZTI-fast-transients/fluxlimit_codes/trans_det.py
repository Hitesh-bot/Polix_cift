#!/usr/bin/env python2.7

"""
    trans_det.py infile outfile

    Aim: Make various plots that would aid detection of transients in CZTI data

    Type trans_det.py -h to get help

    Version: $Rev: 1193 $
    Last Update: $Date: 2016-07-29 11:46:01 +0530 (Fri, 29 Jul 2016) $

"""

# ------------------------------------------------------------------------
# Version history:
# v1.0  : Initial code
# v1.1  : Added a common lightcurve plot
# v1.2  : Minor plotting updates
# v1.3  : Changed default plot to multi-page pdf
# v1.4  : Changed default emin to 20, default outfile to products/czti_lc
# v1.5  : Fixed a bug causing crashes in very small time bins (where most bins were zeros)

from astropy.io import fits
from astropy.stats import sigma_clipped_stats
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.gridspec as gridspec
import sys
from PyPDF2 import PdfReader, PdfWriter
import glob
from astropy.table import Table, Column, vstack
from matplotlib.ticker import MultipleLocator, AutoMinorLocator, FuncFormatter

import argparse

parser = argparse.ArgumentParser()
parser.add_argument("infile", help="Event file to be used for processing", type=str)
parser.add_argument(
    "outfile",
    nargs="?",
    default="products/czti_lc",
    type=str,
    help="Stem to be prepended to all output files",
)
parser.add_argument(
    "--lc_veto", nargs="?", default="no", type=str, help="Veto lcs to be generated"
)
parser.add_argument(
    "--emin",
    help="Lower energy to be used (keV). Default = 20 keV",
    type=float,
    default=20,
)  # set LOW default
parser.add_argument(
    "--emax",
    help="Upper energy to be used (keV). Default = 200 keV",
    type=float,
    default=200,
)  # set LOW default
parser.add_argument(
    "--ebin", help="Energy bin size (keV). Default = 20 keV", type=float, default=20
)  # set LOW default
parser.add_argument(
    "--tmin",
    help="Start time (in spacecraft seconds). Default = start of file",
    type=float,
    default=0,
)  # set LOW default
parser.add_argument(
    "--tmax",
    help="End time (in spacecraft seconds). Default = end of file",
    type=float,
    default=1e15,
)  # set HIGH default
parser.add_argument(
    "--tbin", help="Time bin size (seconds). Default = 20", type=float, default=20
)
parser.add_argument(
    "--tmark",
    help="Time to mark with vertical lines (seconds). Default = None",
    type=float,
    default=-1,
)
parser.add_argument(
    "-p",
    "--plottype",
    help="Type of output file to produce (png, pdf)",
    type=str,
    default="pdf",
)
args = parser.parse_args()
# sys.stdout = open('spectrogram_log.txt', 'w+')

ebins = np.arange(args.emin, args.emax + args.ebin / 100.0, args.ebin)
num_ebins = len(ebins) - 1

hdu = fits.open(args.infile)


def show_stats(lc, name="Lightcurve"):
    peak = max(lc)
    calc = sigma_clipped_stats(lc, sigma=3.0, maxiters=3)
    stats_line = (
        "{peak:9.3f} {mean:9.3f} {med:9.3f} {sig:8.3f} {rat:8.3f} {name}".format(
            peak=peak,
            mean=calc[0],
            med=calc[1],
            sig=calc[2],
            rat=(peak - calc[1]) / calc[2],
            name=name,
        )
    )
    print(stats_line)
    return stats_line


def make_plot(
    h,
    unit="Counts",
    filename="lc",
    title="Lightcurve",
    specscale="linear",
    emin=args.emin,
    emax=args.emax,
    ebin=args.ebin,
    veto="no",
    tbin=args.tbin,
):
    global args, tmin, tmax, times
    lc = np.nansum(h, axis=1) / args.tbin
    spec = np.nansum(h, axis=0) / ebin
    fig1 = plt.figure()
    gs = gridspec.GridSpec(
        2, 2, width_ratios=[3, 1], height_ratios=[2, 1], hspace=0.2, wspace=0.05
    )

    # Energy-time plot
    ax_et = fig1.add_subplot(gs[0])
    ax_et.imshow(
        np.transpose(h), extent=(tmin, tmax, emin, emax), origin="lower", aspect="auto"
    )  # left, right, bottom, top
    fig1.suptitle("Quadrant " + ["A", "B", "C", "D"][quad])
    ax_et.set_ylabel("Energy (keV)", color="black", fontsize="small")
    # ax_et.set_xlabel('Time (sec)', color='red')
    ax_et.xaxis.set_label_position("top")
    if args.tmark > 0:
        # ax_et.axvline([args.tmark], color='black', linestyle='dashed', label='Marked times')
        ax_et.annotate(
            "",
            fontsize="xx-small",
            xy=(float(args.tmark), emax),
            xytext=(float(args.tmark), emax + 15),
            arrowprops=dict(facecolor="black", shrink=0.001),
        )
        ax_et.annotate(
            "",
            fontsize="xx-small",
            xy=(float(args.tmark), emin),
            xytext=(float(args.tmark), emin - 15),
            arrowprops=dict(facecolor="black", shrink=0.001),
        )
    ax_et.set_ylim(emin, emax)
    ax_et.yaxis.set_minor_locator(AutoMinorLocator(5))
    ax_et.xaxis.set_minor_locator(MultipleLocator(tbin * 2.5))
    offset = ax_et.xaxis.get_offset_text()
    offset.set_size("x-small")
    ax_et.ticklabel_format(style="plain")
    plt.xticks(fontsize="x-small")
    plt.yticks(fontsize="x-small")

    # Energy spectrum
    ax_e = fig1.add_subplot(gs[1])
    eplot = 0.5 * (ebins[1:] + ebins[:-1])
    ax_e.plot(spec, eplot, "-", fillstyle="none", lw=1, color="black")
    ax_e.set_xscale(specscale)
    ax_e.set_ylim(emin, emax)
    ax_e.xaxis.set_ticks_position("top")
    # plt.setp( ax_e.xaxis.get_majorticklabels(), rotation=45 )
    ax_e.set_xlabel(unit + "/keV", color="black", fontsize="small")
    # ax_e.set_ylabel('Energy (keV)', color='red')
    ax_e.yaxis.set_ticks_position("right")
    ax_e.yaxis.set_minor_locator(AutoMinorLocator(5))
    offset = ax_e.xaxis.get_offset_text()
    offset.set_size("x-small")
    plt.xticks(fontsize="x-small")
    plt.yticks(fontsize="x-small")
    ax_e.grid(alpha=0.3)

    # Time (lightcurve)
    ax_t = plt.subplot(gs[2])
    tplot = 0.5 * (times[1:] + times[:-1])
    if veto == "yes":
        ax_t.plot(tplot, lc[1:], lw=1, color="black")
    else:
        ax_t.plot(tplot, lc, lw=1, color="black")
    ax_t.set_ylabel(unit + "/sec", color="black", fontsize="small")
    ax_t.set_xlabel("Time (sec)", color="black", fontsize="small")
    ylims = ax_t.get_ylim()
    yupper = ylims[1] + 0.30 * (ylims[1] - ylims[0])
    if args.tmark > 0:
        ax_t.axvline(
            [args.tmark],
            color="black",
            alpha=0.8,
            lw=0.8,
            linestyle="dashed",
            label="Marked times",
        )
    ax_t.set_ylim(ylims[0], yupper)
    ax_t.set_xlim(tmin, tmax)
    ax_t.legend(fontsize="small", framealpha=0.5)
    # ylims = plt.ylim()
    ax_t.legend(fontsize="x-small", framealpha=0.5)
    ax_t.yaxis.set_minor_locator(AutoMinorLocator(5))
    ax_t.xaxis.set_minor_locator(MultipleLocator(tbin * 2.5))
    offset = ax_t.xaxis.get_offset_text()
    offset.set_size("x-small")
    plt.xticks(fontsize="x-small")
    plt.yticks(fontsize="x-small")
    ax_t.ticklabel_format(style="plain")
    ax_t.grid(alpha=0.3)

    # Count rate histogram
    ax_stats = fig1.add_subplot(gs[3])
    lc_stats = np.histogram(lc, bins=np.linspace(ylims[0], ylims[1], 20))
    plot_ticks = 0.5 * (lc_stats[1][1:] + lc_stats[1][:-1])
    ax_stats.plot(lc_stats[0], plot_ticks, lw=1, color="black")
    ax_stats.set_xlabel("number of bins", color="black", fontsize="small")
    # ax_stats.set_ylabel(unit+"/sec", color='red')
    # ax_stats.yaxis.set_label_position('right')
    ax_stats.yaxis.set_ticks_position("right")
    ax_stats.yaxis.set_minor_locator(AutoMinorLocator(5))
    ax_stats.xaxis.set_minor_locator(AutoMinorLocator(5))
    plt.xticks(fontsize="x-small")
    plt.yticks(fontsize="x-small")
    ax_stats.grid(alpha=0.3)

    if args.plottype == "pdf":
        plotfile.savefig()
    else:
        plt.savefig(args.outfile + "_" + filename + "." + args.plottype)
    return lc


# ------------------------------------------------------------------------
# Main code begins
lc_all = []
times_all = []

if args.plottype == "pdf":
    plotfile = PdfPages("{stem}_lightcurves.pdf".format(stem=args.outfile))

all_quads = ["A", "B", "C", "D"]
bad_quads = []
for quad in range(len(all_quads)):
    quadname = all_quads[quad]
    print("Quadrant", quadname)
    print("  Peak      Mean      Median     Sigma   Signif Name")
    data = hdu[quad + 1].data

    try:
        tmin = max(
            (min(data["time"]), args.tmin)
        )  # Start at datastart or args.tmin, whichever comes LATER
        tmax = min(
            (max(data["time"]), args.tmax)
        )  # End at dataend or args.tmax, whichever comes FIRST
    except ValueError:
        print(f"ValueError: Probably no events in this quadrant given the time range. Skipping the plot generation for Quad {quadname}")
        bad_quads.append(quadname)
        continue

    times = np.arange(tmin, tmax + args.tbin / 100.0, args.tbin)

    try:
        h = np.histogram2d(data["time"], data["energy"], bins=(times, ebins))
    except IndexError:
        print(
            f"IndexError: Probably no events in this quadrant given the time range. Skipping the plot generation for Quad {quadname}."
        )
        bad_quads.append(quadname)
        continue
    times_all.append(times)

    h = h[0]
    
    # sigma_clipped_stats(data, sigma=5.0, iters=3)
    sigmas = np.zeros(num_ebins)
    medians = np.zeros(num_ebins)
    hnorm = np.zeros(np.shape(h))
    hsub = np.zeros(np.shape(h))
    for count in range(num_ebins):
        calc = sigma_clipped_stats(h[:, count], sigma=3.0, maxiters=3)
        medians[count] = calc[1]
        if calc[2] != 0:
            sigmas[count] = calc[2]
        else:
            sigmas[count] = 1.0
        hsub[:, count] = h[:, count] - medians[count]
        hnorm[:, count] = (h[:, count] - medians[count]) / sigmas[count]

    lc = make_plot(
        h,
        filename="{q}_lc".format(q=quadname),
        title="Lightcurves: Quadrant {q}".format(q=quadname),
        specscale="log",
    )
    lcsub = make_plot(
        hsub,
        unit="Excess counts",
        filename="{q}_lcsub".format(q=quadname),
        title="Lightcurves: Quadrant {q}".format(q=quadname),
    )
    lcnorm = make_plot(
        hnorm,
        unit="Strength",
        filename="{q}_lcnorm".format(q=quadname),
        title="Lightcurves: Quadrant {q}".format(q=quadname),
    )

    lc_all.append(lc)

    # Combined lightcurves
    fig = plt.figure()
    gs = gridspec.GridSpec(2, 1, height_ratios=[2, 1], hspace=0.2)
    ax_top = fig.add_subplot(gs[0])
    ax_top.set_title("Lightcurves: Quadrant " + quadname)
    tplot = 0.5 * (times[1:] + times[:-1])
    # plt.plot(tplot, lc, label="{emin:0.1f}-{emax:0.1f} keV lightcurve".format(emin=args.emin, emax=args.emax))
    ax_top.plot(tplot, lcsub, label="Median spectrum subtracted lightcurve")
    ax_top.set_ylabel("Counts/sec", color="black")
    # ax_top.set_xlabel("Time (sec)", color='red')
    ylims = ax_top.get_ylim()
    yupper = ylims[1] + 0.20 * (ylims[1] - ylims[0])
    if args.tmark > 0:
        ax_top.axvline(
            [args.tmark],
            color="black",
            alpha=0.8,
            lw=0.8,
            linestyle="dashed",
            label="Marked times",
        )
    ax_top.set_ylim(ylims[0], yupper)
    ax_top.set_xlim(tmin, tmax)
    plt.xticks(fontsize="small")
    plt.yticks(fontsize="small")
    ax_top.xaxis.set_minor_locator(MultipleLocator(args.tbin * 2.5))
    ax_top.yaxis.set_minor_locator(AutoMinorLocator(5))
    offset = ax_top.xaxis.get_offset_text()
    offset.set_size("x-small")
    ax_top.legend(fontsize="x-small", handlelength=1, framealpha=0.5)
    ax_top.grid(alpha=0.3)

    ax_bottom = plt.subplot(gs[1])
    ax_bottom.plot(
        tplot, lcnorm, label="Mean spectrum subtracted + normalized lightcurve"
    )
    ax_bottom.set_xlabel("Time (sec)", color="black")
    ax_bottom.set_ylabel("Significance")
    ylims = ax_bottom.get_ylim()
    yupper = ylims[1] + 0.40 * (ylims[1] - ylims[0])
    if args.tmark > 0:
        ax_bottom.axvline(
            [args.tmark],
            color="black",
            alpha=0.8,
            lw=0.8,
            linestyle="dashed",
            label="Marked times",
        )
    ax_bottom.set_ylim(ylims[0], yupper)
    ax_bottom.set_xlim(tmin, tmax)
    plt.xticks(fontsize="small")
    plt.yticks(fontsize="small")
    ax_bottom.xaxis.set_minor_locator(MultipleLocator(args.tbin * 2.5))
    ax_bottom.yaxis.set_minor_locator(AutoMinorLocator(5))
    offset = ax_bottom.xaxis.get_offset_text()
    offset.set_size("x-small")
    ax_bottom.legend(fontsize="x-small", handlelength=1, framealpha=0.5)
    ax_bottom.grid(alpha=0.3)
    if args.plottype == "pdf":
        plotfile.savefig()
    else:
        plt.savefig(
            "{stem}_{q}_lightcurves.{ext}".format(
                stem=args.outfile, q=quadname, ext=args.plottype
            )
        )

    # Crude estimate of significance
    lc_stats = show_stats(lc, "LC  ")
    lcsub_stats = show_stats(lcsub, "Sub ")
    lcnorm_stats = show_stats(lcnorm, "Norm")

for bads in bad_quads:
    all_quads.remove(bads)
print("All good quadrants:", all_quads)
print("Bad quadrants:", bad_quads)

fig = plt.figure()
for quad in range(len(all_quads)):
    # plot all 4 lightcurves on a single plot
    quadname = all_quads[quad]
    times = times_all[quad]
    lc = lc_all[quad]
    tplot = 0.5 * (times[1:] + times[:-1])
    print()
    plt.plot(tplot, lc, alpha=0.8, label=quadname)
    plt.ylabel("Counts/sec")
    plt.xlabel("Time (sec)")
plt.legend(fontsize="small", handlelength=0.5, labelspacing=0.2, ncols=2)
plt.title(f"{args.tbin}s CZT LC")

if args.tmark > 0:
    plt.axvline(
        [args.tmark],
        color="black",
        alpha=0.8,
        lw=0.8,
        linestyle="dashed",
        label="Marked times",
    )

if args.plottype == "pdf":
    plotfile.savefig()

else:
    plt.savefig(args.outfile + "_lcall." + args.plottype)

if args.plottype == "pdf":
    plotfile.close()
    fig.set_size_inches(5, 4)
    fig.set_dpi(120)
    plt.savefig("snap_" + args.outfile + "_czt.png")
    plt.close("all")
    old_pdf_name = glob.glob(f"{args.outfile}_lightcurves.pdf")
    print(old_pdf_name[0])
    old_pdf = PdfReader(old_pdf_name[0])
    new_pdf_writer = PdfWriter()
    new_pdf_writer.add_page(old_pdf.pages[-1])
    for i in range(len(old_pdf.pages) - 1):
        new_pdf_writer.add_page(old_pdf.pages[i])
    with open(old_pdf_name[0], "wb") as f:
        new_pdf_writer.write(f)


## Veto Lcs
# tmark = tmark.astype(float)
# tbin = float(tbin)
# tmin = float(tmin)
# tmax = float(tmax)
if args.lc_veto == "yes":
    if args.plottype == "pdf":
        plotfilename = "{stem}_lightcurves_veto.pdf".format(stem=args.outfile)
    plotfile = PdfPages(plotfilename)
    # print eventfile
    gains = np.array([5.591, 5.594, 5.943, 5.222])
    offsets = np.array([-56.741, -41.239, -41.682, -26.528])
    channel_emin = 0
    channel_emax = 128
    channel_ebin = 1.0

    tbl = Table(hdu[5].data)
    tbin = args.tbin
    tmin = args.tmin
    tmax = args.tmax
    tmark = args.tmark

    tmin = tmin - 50.0 * tbin
    tmax = tmax + 50.0 * tbin
    t_min = max(
        (min(data["Time"]), tmin)
    )  # Start at datastart or args.tmin, whichever comes LATER
    t_max = min(
        (max(data["Time"]), tmax)
    )  # End at dataend or args.tmax, whichever comes FIRST
    channel_ebins = np.arange(
        channel_emin, channel_emax + channel_ebin / 100.0, channel_ebin
    )
    num_ebins = len(channel_ebins) - 1
    lc_all = []
    times_all = []
    for quad in range(4):
        quadname = ["A", "B", "C", "D"][quad]
        data = tbl[tbl["QuadID"] == quad]

        hist2d = data["VetoSpec"][:, 0:128]

        times = np.arange(t_min, t_max + tbin, tbin)
        times_all.append(times)
        n = int(tbin)

        bin_start = np.where(data["Time"] >= t_min)[0][0]
        bin_end = np.where(data["Time"] <= t_max)[0][-1]

        hist2d = np.array(hist2d[bin_start:bin_end])

        ebins = channel_ebins * gains[quad] + offsets[quad]
        emin = channel_emin * gains[quad] + offsets[quad]
        emax = channel_emax * gains[quad] + offsets[quad]
        ebin = int(np.round(channel_ebin * gains[quad], 0))
        h = []
        for i in range(len(times)):
            h.append(np.sum(hist2d[n * i : n * (i + 1)], axis=0))
            # times.append(np.mean(times_init[i:i+1]))
        h = np.array(h)

        # print(t_min, t_max, tbin)
        # print("veto", np.shape(h), len(times))
        if (len(h) != len(times)) or tmark >= max(data["Time"]):
            print("length not same error")

        sigmas = np.zeros(num_ebins)
        medians = np.zeros(num_ebins)
        hnorm = np.zeros(np.shape(h))
        hsub = np.zeros(np.shape(h))
        for count in range(num_ebins):
            calc = sigma_clipped_stats(h[:, count], sigma=3.0, maxiters=3)
            medians[count] = calc[1]
            if calc[2] != 0:
                sigmas[count] = calc[2]
            else:
                sigmas[count] = 1.0
            hsub[:, count] = h[:, count] - medians[count]
            hnorm[:, count] = (h[:, count] - medians[count]) / sigmas[count]
        lc = make_plot(
            h,
            filename="{q}_lc_veto".format(q=quadname),
            title="LC:Quad {q}".format(q=quadname),
            specscale="log",
            veto="yes",
            emin=emin,
            emax=emax,
            ebin=ebin,
            tbin=tbin,
        )
        lcsub = make_plot(
            hsub,
            unit="Excess counts",
            filename="{q}_lcsub_veto".format(q=quadname),
            title="LC-median subtracted:Quad {q}".format(q=quadname),
            emin=emin,
            emax=emax,
            ebin=ebin,
            veto="yes",
            tbin=tbin,
        )
        lcnorm = make_plot(
            hnorm,
            unit="Strength",
            filename="{q}_lcnorm_veto".format(q=quadname),
            title="LC-normalised:Quad {q}".format(q=quadname),
            emin=emin,
            emax=emax,
            ebin=ebin,
            veto="yes",
            tbin=tbin,
        )
        # lc_justlast_band = make_plot(plotfile,h[:,110:],ebin,tbin,quad,ebins[110],ebins[-1],ebins[110:],t_min,t_max,times,tmark, filename="{q}_lc_veto".format(q=quadname), title="LC last bands:Quad {q}".format(q=quadname), specscale='log')
        # lcnorm = make_plot(plotfile,hnorm[:,110:],ebin,tbin,quad,ebins[110],ebins[-1],ebins[110:],t_min,t_max,times,tmark, unit="Strength", filename="{q}_lcnorm_veto".format(q=quadname), title="LC-normalised last band:Quad {q}".format(q=quadname))
        lc_all.append(lc)

        # Combined lightcurves
        fig = plt.figure()
        gs = gridspec.GridSpec(2, 1, height_ratios=[2, 1])
        ax_top = fig.add_subplot(gs[0])
        ax_top.set_title("LightCurves: Quad " + quadname)
        tplot = times
        if len(tplot) != len(lc):
            tplot = np.array(0.5 * (tplot[1:] + tplot[:-1]))
        ax_top.plot(
            tplot,
            lc,
            alpha=0.9,
            label="{emin:0.1f}-{emax:0.1f} keV lightcurve".format(emin=emin, emax=emax),
        )
        ax_top.plot(
            tplot, lcsub, alpha=0.9, label="Median spectrum subtracted lightcurve"
        )
        ax_top.set_ylabel("Counts/sec", color="black")
        # ax_top.set_xlabel("Time (sec)", color='red')
        ylims = ax_top.get_ylim()
        yupper = ylims[1] + 0.20 * (ylims[1] - ylims[0])
        if tmark > 0:
            ax_top.axvline(
                tmark,
                color="black",
                alpha=0.8,
                lw=0.8,
                linestyle="dashed",
                label="Marked times",
            )
        ax_top.set_ylim(ylims[0], yupper)
        ax_top.set_xlim(t_min, t_max)
        plt.xticks(fontsize="small")
        plt.yticks(fontsize="small")
        ax_top.xaxis.set_minor_locator(MultipleLocator(tbin * 2.5))
        ax_top.yaxis.set_minor_locator(AutoMinorLocator(5))
        offset = ax_top.xaxis.get_offset_text()
        offset.set_size("x-small")
        ax_top.legend(fontsize="x-small", handlelength=1, framealpha=0.5)
        ax_top.grid(alpha=0.3)

        ax_bottom = fig.add_subplot(gs[1])
        ax_bottom.plot(
            tplot,
            lcnorm,
            alpha=0.9,
            label="Mean spectrum subtracted + normalized lightcurve",
        )
        ax_bottom.set_xlabel("Time (sec)", color="black")
        ax_bottom.set_ylabel("Significance")
        ylims = ax_bottom.get_ylim()
        yupper = ylims[1] + 0.40 * (ylims[1] - ylims[0])
        if tmark > 0:
            ax_bottom.axvline(
                tmark,
                color="black",
                alpha=0.8,
                lw=0.8,
                linestyle="dashed",
                label="Marked times",
            )
        ax_bottom.set_ylim(ylims[0], yupper)
        ax_bottom.set_xlim(t_min, t_max)
        plt.xticks(fontsize="small")
        plt.yticks(fontsize="small")
        ax_bottom.xaxis.set_minor_locator(MultipleLocator(tbin * 2.5))
        ax_bottom.yaxis.set_minor_locator(AutoMinorLocator(5))
        offset = ax_bottom.xaxis.get_offset_text()
        offset.set_size("x-small")
        ax_bottom.legend(fontsize="x-small", handlelength=1, framealpha=0.5)
        ax_bottom.grid(alpha=0.3)

        if args.plottype == "pdf":
            plotfile.savefig()
            plt.close("all")
        else:
            plt.savefig(
                "{stem}_{q}_lightcurves_veto.{ext}".format(
                    stem=args.outfile, q=quadname, ext=args.plottype
                )
            )

    lc_stats = show_stats(lc, "LC  ")
    lcsub_stats = show_stats(lcsub, "Sub ")
    lcnorm_stats = show_stats(lcnorm, "Norm")

    fig = plt.figure()
    for quad in range(4):
        # plot all 4 lightcurves on a single plot
        quadname = ["A", "B", "C", "D"][quad]
        lc = lc_all[quad]
        tplot = np.array(times)
        if len(tplot) != len(lc):
            minlen = min(len(tplot), len(lc))
            if len(tplot) > len(lc):
                tplot = tplot[0:minlen]
            else:
                lc = lc[0:minlen]
        plt.plot(tplot, lc, alpha=0.8, label=quadname)
        plt.ylim()
        plt.xlim(t_min, t_max)
        plt.ylabel("Counts/sec")
        plt.xlabel("Time (sec)")
    plt.legend(fontsize="small", handlelength=0.5, labelspacing=0.2, ncols=2)
    plt.title(f"{tbin}s Veto LC")
    if tmark > 0:
        plt.axvline(
            tmark,
            color="black",
            alpha=0.8,
            lw=0.8,
            linestyle="dashed",
            label="Marked times",
        )
    if args.plottype == "pdf":
        plotfile.savefig()
    else:
        plt.savefig(args.outfile + "_lcallveto." + args.plottype)
    if args.plottype == "pdf":
        fig.set_size_inches(5, 4)
        fig.set_dpi(120)
        plt.savefig("snap_" + args.outfile + "_veto.png")
        plt.close("all")
        plotfile.close()
        old_pdf_name = glob.glob(f"{args.outfile}_lightcurves_veto.pdf")
        print(old_pdf_name[0])
        old_pdf = PdfReader(old_pdf_name[0])
        new_pdf_writer = PdfWriter()
        new_pdf_writer.add_page(old_pdf.pages[-1])
        for i in range(len(old_pdf.pages) - 1):
            new_pdf_writer.add_page(old_pdf.pages[i])
        with open(old_pdf_name[0], "wb") as f:
            new_pdf_writer.write(f)
