#!/usr/bin/env python2.7
import numpy as np
import healpy as hp
import argparse
from astropy.table import Table, Column
from All_angles import *
from ligo.skymap.io import fits as ft


def theta_phi_li_to_thetax_thetay(theta, phi):
    theta = np.deg2rad((theta))
    phi = np.deg2rad((phi))
    cz = np.cos(theta)
    cx = np.sin(theta) * np.cos(phi)
    cy = np.sin(theta) * np.sin(phi)
    thetax = u.rad.to(u.deg) * (np.arctan2(cx, cz))
    thetay = u.rad.to(u.deg) * (np.arctan2(cy, cz))
    return thetax, thetay


def resample(table):
    new_table = table.copy()
    new_table.remove_rows(range(len(new_table)))

    theta_gridpt = table["Massmodel_Grid_Theta"]
    phi_gridpt = table["Massmodel_Grid_Phi"]

    final_grdpnt = []

    for i in range(len(theta_gridpt)):
        if (theta_gridpt[i], phi_gridpt[i]) not in final_grdpnt:
            final_grdpnt.append((theta_gridpt[i], phi_gridpt[i]))
            new_table.add_row(table[i])
        else:
            ind_th = np.where(new_table["Massmodel_Grid_Theta"] == theta_gridpt[i])[0]
            ind_ph = np.where(new_table["Massmodel_Grid_Phi"] == phi_gridpt[i])[0]
            for k in ind_th:
                if k in ind_ph:
                    ind = k
            new_table["Probability"][ind] = (
                new_table["Probability"][ind] + table["Probability"][i]
            )

    return new_table


def grid_points(transient_theta, transient_phi, code_dir):
    theta_li = np.array(
        Table.read("/home/czti/Massmodel_v5/v5_thetas.txt", format="ascii")["Theta"]
    )
    phi_li = np.array(
        Table.read("/home/czti/Massmodel_v5/v5_phis.txt", format="ascii")["Phi"]
    )

    transient_theta_li = []
    transient_phi_li = []
    theta_gridpt = []
    phi_gridpt = []
    grid = [[], []]

    for i, j in enumerate(transient_theta):
        transient_theta_li.append(np.repeat(j, len(theta_li)))
        transient_phi_li.append(np.repeat(transient_phi[i], len(phi_li)))
        grid[0].append(theta_li)
        grid[1].append(phi_li)

    theta_diff = abs(np.subtract(grid[0], transient_theta_li))
    phi_diff = abs(np.subtract(grid[1], transient_phi_li))
    total_diff = abs(theta_diff + phi_diff)

    for i in range(len(total_diff)):
        pt = np.argmin(total_diff[i])
        theta_gridpt.append(grid[0][i][pt])
        phi_gridpt.append(grid[1][i][pt])

    thetax, thetay = theta_phi_li_to_thetax_thetay(theta_gridpt, phi_gridpt)

    return theta_gridpt, phi_gridpt, thetax, thetay


def mass_model_grid_points(
    prob, ra_max, dec_max, prob_degrade, nside_mass, index, region, code_dir
):
    t = Table()
    Pixel_index = Column(index, name="Pixel_index")
    Probability = Column(prob_degrade, name="Probability")
    t.add_column(Pixel_index)
    t.add_column(Probability)

    if region == 100:
        t_finite_prob = t[t["Probability"] > 0]
        pix_index = t_finite_prob["Pixel_index"]
        print("\nCalculating RA and Dec of finite probability region\n")

    else:
        region = region / 100.0
        des_sort_prob = np.flip(np.sort(prob_degrade), axis=0)
        cum_sum = np.cumsum(des_sort_prob)
        cut_prob = des_sort_prob[np.argmin(abs(cum_sum - region))]
        t_finite_prob = t[t["Probability"] >= cut_prob]
        pix_index = t_finite_prob["Pixel_index"]

    ra, dec = hp.pix2ang(nside_mass, pix_index, lonlat=True)

    (
        transient_theta,
        transient_phi,
        transient_thetax,
        transient_thetay,
        coo_x,
        coo_y,
        coo_z,
        coo_transient,
        earth,
        earth_czti,
        earth_transient,
        earth_occult_angle,
    ) = txy(args.mkffile, czti_time, ra, dec)

    print("Calculating theta and phi in AstroSat frame of finite probability region\n")

    theta_gridpt, phi_gridpt, thetax_gridpt, thetay_gridpt = grid_points(
        transient_theta, transient_phi, code_dir
    )

    print("Calculating nearest massmodel gridpoint correspoing to theta and phi\n")

    tab = Table()
    tab_visible = Table()

    RA = Column(ra, name="RA")
    DEC = Column(dec, name="Dec")
    th = Column(transient_theta, name="CZTI_theta")
    ph = Column(transient_phi, name="CZTI_phi")
    thx = Column(transient_thetax, name="Thetax")
    thy = Column(transient_thetay, name="Thetay")
    th_grpt = Column(theta_gridpt, name="Massmodel_Grid_Theta")
    ph_grpt = Column(phi_gridpt, name="Massmodel_Grid_Phi")
    thx_grpt = Column(thetax_gridpt.astype(np.float64), name="Massmodel_Grid_Thetax")
    thy_grpt = Column(thetay_gridpt.astype(np.float64), name="Massmodel_Grid_Thetay")
    ear_tra = Column(earth_transient, name="Earth_Transient_Angle")
    tab.add_column(RA)
    tab.add_column(DEC)
    tab.add_column(t_finite_prob["Probability"])
    tab.add_column(th)
    tab.add_column(ph)
    tab.add_column(th_grpt)
    tab.add_column(ph_grpt)
    tab.add_column(thx_grpt)
    tab.add_column(thy_grpt)
    tab.add_column(thx)
    tab.add_column(thy)
    tab.add_column(ear_tra)

    # print(tab)
    print(
        "\nNumber of massmodel grid points inside the finite probablility localisation region are {n} \n".format(
            n=len(tab)
        )
    )

    tab_visible = tab[tab["Earth_Transient_Angle"] >= earth_occult_angle]

    # print(tab_visible)
    print(
        "\nNumber of massmodel grid points inside the finite probablility localisation region that are not earth occulted are {n} ({p} percent of the region)\n".format(
            n=len(tab_visible), p=100 * len(tab_visible) / float(len(tab))
        )
    )

    tab_resamp = resample(tab_visible)

    # print(tab_resamp)
    print(
        "\nNumber of unique massmodel grid points inside the finite probablility localisation region that are not earth occulted are {n} ({p} percent of the region)\n".format(
            n=len(tab_resamp), p=100 * len(tab_resamp) / float(len(tab))
        )
    )

    tab.write(out_path + "/Limits/Massmodel_map_full.txt", format="ascii", overwrite=True)
    tab_visible.write(
        out_path + "/Limits/Massmodel_map_visible.txt", format="ascii", overwrite=True
    )
    tab_resamp.write(out_path + "/Limits/Massmodel_map.txt", format="ascii", overwrite=True)
    print("\n")

    (
        tran_theta,
        tran_phi,
        tran_thetax,
        tran_thetay,
        coo_x,
        coo_y,
        coo_z,
        coo_transient,
        earth_pos,
        earth_czti_ang,
        earth_transient_ang,
        earth_occult_ang,
    ) = txy(args.mkffile, czti_time, ra_max, dec_max)

    grid_tab = Table(names=["Total", "Visible", "Unique"])

    grid_tab.add_row(
        [
            len(tab),
            100 * len(tab_visible) / float(len(tab)),
            100 * len(tab_resamp) / float(len(tab)),
        ]
    )

    grid_tab.write("grid_visibility_tab.txt", format="ascii", overwrite=True)

    f = open("Gridpoints_visibility.txt", "w+")
    f.write(
        "Number of massmodel grid points inside 100% probablility region are {n}\n".format(
            n=len(tab)
        )
    )
    f.write(
        "Number of massmodel grid points inside 100% probablility region that are not earth occulted are {n} ({p} percent of 90%  region)\n".format(
            n=len(tab_visible), p=100 * len(tab_visible) / float(len(tab))
        )
    )
    f.write(
        "Number of unique massmodel grid points inside 100% probablility region that are not earth occulted are {n} ({p} percent of 90%  region)\n".format(
            n=len(tab_resamp), p=100 * len(tab_resamp) / float(len(tab))
        )
    )
    f.write(
        "RA and Dec correponding to maximum probability is {a} and {b} and is not Earth occulted ({d})\n".format(
            a=ra_max, b=dec_max, d=earth_transient_ang
        )
    )
    f.close()
    if earth_transient_ang <= 65.3:
        print(
            "RA and Dec correponding to maximum probability is {a} and {b} and is Earth occulted ({d})".format(
                a=ra_max, b=dec_max, d=earth_transient_ang
            )
        )
        print("\n")
    else:
        print(
            "RA and Dec correponding to maximum probability is {a} and {b} and is not Earth occulted ({d})".format(
                a=ra_max, b=dec_max, d=earth_transient_ang
            )
        )
        print("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Code used to find massmodel gridpoints given a LIGO localization map"
    )
    parser.add_argument("infile", help="Path for input baystar fits file")
    parser.add_argument(
        "mkffile", help="Level1 mkf file used to find AstroSat Location"
    )
    parser.add_argument(
        "trigtime", help="Trigger time of the event in UTC eg: 2019-01-01T01:23:45.67"
    )
    parser.add_argument(
        "--outpath",
        help="Final path where txt files are to to saved, default=./, Must have / at the end of the path",
        type=str,
        default="./",
    )
    parser.add_argument(
        "--nside",
        help="Resolution of the massmodel grid that dictates the degradation of LIGO map",
        type=int,
        default=16,
    )
    parser.add_argument(
        "--region",
        help="Parameter to choose the region of the localised LIGO area (50  or 90  or 100 percent  probability)",
        type=int,
        default=100,
    )
    parser.add_argument(
        "--code_dir",
        help="Full path to the code directory of fluxlimits codes",
        type=str,
        default="/home/czti/CZTI-fast-transients/fluxlimit_codes/",
    )
    args = parser.parse_args()

    filename = args.infile
    out_path = args.outpath
    region = args.region
    mjd_t0 = Time(55197.00, format="mjd")
    trigger_time = Time(args.trigtime)
    czti_time = (trigger_time - mjd_t0).sec

    if "gz" in filename:
        prob = hp.read_map(filename)
    else:
        hdu = ft.read_sky_map(filename)
        prob = hdu[0]
    nside_ligo = hp.get_nside(prob)
    ra_max, dec_max = hp.pix2ang(nside_ligo, np.argmax(prob), lonlat=True)
    nside_mass = args.nside
    scale = hp.nside2npix(nside_ligo) / float(hp.nside2npix(nside_mass))

    prob_degrade = (hp.ud_grade(prob, nside_mass)) * scale
    print("Degrading the resolution of healpy map to nside 16\n")
    print("Scaling the probability to make the cumilative sum 1.\n")
    index = np.arange(hp.nside2npix(nside_mass))

    mass_model_grid_points(
        prob, ra_max, dec_max, prob_degrade, nside_mass, index, region, args.code_dir
    )