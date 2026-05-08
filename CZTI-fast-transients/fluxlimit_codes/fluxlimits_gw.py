#!/usr/bin/env python2.7
import os
from scipy import integrate
from scipy.interpolate import griddata
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
import astropy.coordinates as coo
import astropy.units as u

import numpy as np

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap

import argparse


# Define Powerlaw and Band
def powerlaw(E, alpha):
    return E**alpha


def band(E, alpha, beta, Ep):
    mask = (alpha - beta) * Ep >= E
    return np.append(
        (E[mask] / 100) ** alpha * np.exp(-E[mask] / Ep),
        ((alpha - beta) * Ep / 100) ** (alpha - beta)
        * np.exp(beta - alpha)
        * (E[~mask] / 100) ** beta,
    )


# Define function to select spectral type
def spectra(typ, E, alpha, beta, Ep):
    if typ == "powerlaw":
        return powerlaw(E, alpha)
    else:
        return band(E, alpha, beta, Ep)


# Function to calculate Total counts for each Thx and Thy
def countrate(typ, alpha, beta, Ep, qmask, inbase):
    En = np.append(np.arange(20, 41, 5.0), np.arange(50, 200, 10.0))
    angles = np.loadtxt("/home/czti/Massmodel_v2/eff_area_files/angle_list.txt")

    data = {En[k]: np.array([]) for k in range(En.size)}

    for i in range(En.size):
        data[En[i]] = np.loadtxt(
            "/home/czti/Massmodel_v2/eff_area_files/angle_eff_area_%d.txt" % En[i]
        )

    K = np.zeros((angles.shape[0], 3))
    K[:, :2] = angles

    for i in range(angles.shape[0]):
        eff_area = np.zeros((En.size, 4))
        for j in range(En.size):
            eff_area[j, :] = data[En[j]][
                np.where(
                    np.logical_and(
                        data[En[j]][:, 0] == angles[i, 0],
                        data[En[j]][:, 1] == angles[i, 1],
                    )
                )
            ][:, 2:]
        eff_area[:, qmask] = 0
        K[i, 2] = integrate.simps(
            eff_area[:, :].sum(1) * spectra(typ, En, alpha, beta, Ep), En
        )
    np.savetxt(
        "countrate_aplha_{aph}.txt".format(aph=alpha),
        K,
        "%3.1f\t\t%3.1f\t\t%2.3f",
        header=" Thx\t\tThy\t\tN_Total",
    )
    return K, data, angles


# Function to calculate fluxlimits for each Thx, Thy
def calc_fluxlimit(K, data, angles, tbin, typ, alpha, beta, Ep, qmask, inbase, far):
    En = np.append(np.arange(20, 41, 5.0), np.arange(50, 200, 10.0))

    hdu = fits.open(
        inbase
        + "rates/far{far:1.1f}_{tbin:s}_hist_tbin{tbin:s}.fits".format(
            tbin=tbin, far=far
        )
    )
    quad = np.array(["A", "B", "C", "D"])
    quad = np.delete(quad, qmask)
    cutoff_rate = 0
    for i in range(quad.size):
        cutoff_rate = cutoff_rate + hdu[1].header["RATE_%s" % quad[i]]
    norm = cutoff_rate / K[:, 2]

    F = np.zeros((angles.shape[0], 3))
    F[:, :2] = angles

    for i in range(angles.shape[0]):
        F[i, 2] = (
            integrate.simps(spectra(typ, En, alpha, beta, Ep) * En, En)
            * (norm[i] * u.keV.to(u.erg))
            / float(tbin)
        )
    np.savetxt(
        "tbin_{tbin:s}_Fluxlimit.txt".format(tbin=tbin),
        F,
        "%3.3f\t\t%3.3f\t\t%2.6e",
        header=" ThX\t\tThY\t\tFlux",
    )

    return F


if __name__ == "__main__":
    parser = argparse.ArgumentParser()

    # parser.add_argument("mkffile", type=str, help=" Level 1 mkf file")
    parser.add_argument(
        "trigtime", type=str, help="Trigtime in YYYY-MM-DDTHH:MM:SS format"
    )
    parser.add_argument("outname", type=str, help="stem for final file")
    parser.add_argument(
        "-b", "--tbin", help="Binning times default=[0.1, 1.0, 10.0]", action="append"
    )
    parser.add_argument(
        "--only_map", dest="only_map", action="store_true"
    )  # If option not given, args.plotlc becomes False
    parser.add_argument(
        "--mask_quad",
        nargs="+",
        type=int,
        help="List of bad quadrants if any",
        default=[],
    )
    parser.add_argument(
        "--spectra",
        type=str,
        help=" Spectra type (powerlaw or band), default is Powerlaw with alpha = -1",
        default="powerlaw",
    )
    parser.add_argument(
        "--alpha",
        type=float,
        help="Photon powerlaw index for powerlaw function and band function, default = -1 ",
        default=-1,
    )
    parser.add_argument(
        "--beta", type=float, help=" Beta value for Band function", default=-1
    )
    parser.add_argument(
        "--E_peak", type=float, help="Epeak value for Band function", default=150
    )
    parser.add_argument(
        "--inbase",
        type=str,
        help="Base directroy for pixarea and angle files, default is current dir",
        default="./",
    )
    parser.add_argument(
        "--far", type=str, help="False alarm rate, default is 0.1", default=0.1
    )
    parser.add_argument(
        "--outbase",
        type=str,
        help="Output pdf file prefix, default is none",
        default="",
    )

    args = parser.parse_args()
    # Load mkf file and convert Trig time
    print("Loading mkf data and calculating trigger time in AstroSat seconds...\n")
    # mkfdata = fits.getdata(args.mkffile, 1)
    mission_time = Time(args.trigtime) - Time("2010-01-01 00:00:00")
    trigtime = mission_time.sec

    if args.tbin is None:
        tbin = ["0.1", "1.0", "10.0"]
    else:
        tbin = args.tbin

    args.tbin = tbin

    # Calculate counterate from energy files.

    print("Calculating countrate and fluxlimits...\n")
    K, data, angles = countrate(
        args.spectra, args.alpha, args.beta, args.E_peak, args.mask_quad, args.inbase
    )

    for tb in tbin:
        F = calc_fluxlimit(
            K,
            data,
            angles,
            tb,
            args.spectra,
            args.alpha,
            args.beta,
            args.E_peak,
            args.mask_quad,
            args.inbase,
            args.far,
        )
