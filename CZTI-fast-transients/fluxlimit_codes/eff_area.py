#!/usr/bin/env python2.7

import glob
import os, math
from os import listdir
from astropy.io import fits
import numpy as np

# import matplotlib.pyplot as plt
from astropy.table import Table
from astropy.io import ascii
import argparse
import subprocess as subp


def theta_phi_to_thetax_thetay(theta, phi):
    """function for converting theta phi to thetax and thetay"""
    theta = np.deg2rad(theta)
    phi = np.deg2rad(phi)
    cz = np.cos(theta)
    cx = np.sin(theta) * np.cos(phi)
    cy = np.sin(theta) * np.sin(phi)
    thetax = np.rad2deg(np.arctan2(cx, cz))
    thetay = np.rad2deg(np.arctan2(cy, cz))
    return thetax, thetay


def pixel_row(quad_map, quad_id, det_id, pix_id):
    det_id = np.array(det_id, dtype="int32")
    pix_id = np.array(pix_id, dtype="int32")

    ind_detx = (det_id % 4) * 16 + (pix_id % 16)
    ind_dety = (det_id // 4) * 16 + (pix_id // 16)

    detx = 63 * quad_map[quad_id, 0] - ((-1) ** (quad_map[quad_id, 1])) * ind_detx
    dety = 63 * quad_map[quad_id, 1] - ((-1) ** (quad_map[quad_id, 0])) * ind_dety

    pix_row = quad_id * 4096 + detx * 64 + dety
    return pix_row


def filter_pixels(quad_map, badpix, grade):
    hdu = fits.open(badpix)
    rows = np.array([], dtype=int)
    for i in range(1, 5):
        data = hdu[i].data
        mask = data["PIX_FLAG"] > grade
        filt_data = data[~mask]
        row_id = pixel_row(quad_map, i - 1, filt_data["DETID"], filt_data["PIXID"])
        rows = np.concatenate((rows, row_id))
    return rows


def eff_area(theta_list, phi_list, E, quad_map, args):
    """function for calculating eff_area"""

    # In case any energy files from any direction are missing
    missing = Table(names=["thetax", "thetay", "en"])  # ,dtype=['f4', 'f4', 'f4'])
    missing.write("./Limits/missing_dir.txt", format="ascii", overwrite=True)

    # Filter out data from unwanted grade pixels
    good_pix = filter_pixels(quad_map, args.bdpix, args.grade)

    for k in range(len(theta_list)):
        theta = theta_list[k]
        phi = phi_list[k]
        print(
            "Grabbing the required fits files for theta "
            + str(theta)
            + " and phi "
            + str(phi)
        )

        # changing theta, phi to thetax, thetay
        thetax, thetay = theta_phi_to_thetax_thetay(theta, phi)
        print(thetax, thetay)
        print("Conveting theta phi to thetax and thetay")

        # try:
        print(
            "/home/czti/Massmodel_v5/eff_dir_files/T"
            + "{:06.2f}".format(theta)
            + "_"
            + "P"
            + "{p:06.2f}*".format(p=phi)
        )
        filepath = glob.glob(
            "/home/czti/Massmodel_v5/eff_dir_files/T"
            + "{:06.2f}".format(theta)
            + "_"
            + "P"
            + "{p:06.2f}*".format(p=phi)
        )[0]

        print(filepath, "Y")
        data = fits.getdata(filepath)
        fact = np.zeros(len(data[:, 0]))
        for p in good_pix:
            fact[p] = 1.0

        for i, en in enumerate(E):
            count = data[:, i]
            count = count * fact

            quad0count = np.sum(count[:4096]) / 55.5
            quad1count = np.sum(count[4096 : 4096 * 2]) / 55.5
            quad2count = np.sum(count[4096 * 2 : 4096 * 3]) / 55.5
            quad3count = np.sum(count[4096 * 3 : 4096 * 4]) / 55.5
            # Open the energy file and write the output
            if k == 0:
                t = Table(names=["#thetax", "thetay", "A", "B", "C", "D"])
            else:
                t = Table.read("angle_eff_area_" + str(en) + ".txt", format="ascii")
            t.add_row(
                [
                    np.round(thetax, 2),
                    np.round(thetay, 2),
                    np.round(quad0count, 4),
                    np.round(quad1count, 4),
                    np.round(quad2count, 4),
                    np.round(quad3count, 4),
                ]
            )
            t.write(
                "angle_eff_area_" + str(en) + ".txt", format="ascii", overwrite=True
            )
            print("Writing it into text file")

        if k == 0:
            ang = Table(names=["#ThX", "Thy"])
        else:
            ang = Table.read("angle_list.txt", format="ascii")
        ang.add_row([np.round(thetax, 2), np.round(thetay, 2)])
        ang.write("angle_list.txt", format="ascii", overwrite=True)

    return None


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("outname", type=str, help="Name of the location")
    parser.add_argument("theta", type=float, help="Theta of the grid point")
    parser.add_argument("phi", type=float, help="Phi of the grid point")
    parser.add_argument(
        "--bdpix",
        type=str,
        help="Path to badpix file",
        default="/home/czti/czti_pipeline_v3/czti_caldb_20221209/data/as1/czti/bcf/AS1cztbadpix20220720v03.fits",
    )
    parser.add_argument(
        "--grade",
        type=int,
        help="Cut-off on grade\
        Every pixel above this grade will be discarded",
        default=5,
    )

    args = parser.parse_args()

    # Reading the txt file in which angles for which eff area\
    # need to be calculated are present

    theta_li = [args.theta]
    phi_li = [args.phi]
    # theta_li = Table.read("/home/czti/Massmodel_v5/v5_thetas.txt", format="ascii")[
    #     "Theta"
    # ]
    # phi_li = Table.read("/home/czti/Massmodel_v5/v5_phis.txt", format="ascii")["Phi"]

    quad_map = np.array([[0, 1], [1, 0], [1, 0], [0, 1]])

    # creating txt file for each energy and then append eff_areas for all angles

    E0 = np.arange(20, 41, 5.0)
    E1 = np.arange(50, 201, 10.0)
    E = np.append(E0, E1)
    tab_E = []

    if not os.path.isdir("eff_area_files"):
        os.mkdir("eff_area_files")

    eff_area(theta_li, phi_li, E, quad_map, args)

    subp.call(["mv angle_* eff_area_files"], shell=True)