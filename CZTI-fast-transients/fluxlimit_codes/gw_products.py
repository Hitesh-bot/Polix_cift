"""
Code that generates GW analysis data products. 
Skymaps, generates the GCN. 
"""

import argparse
import glob
import subprocess as subp
import os

from ligo.skymap.io import read_sky_map
import ligo.skymap.plot
import matplotlib.pyplot as plt
import healpy as hp
import numpy as np
from astropy.io import fits
import astropy.units as u
import astropy.coordinates as coo
import astropy.constants as con
import numpy as np
from astropy.time import Time


def get_earth_location(astrosattime, mkffile):
    """
    Get RA, dec, angular size of earth
    """
    mkfdata = fits.getdata(mkffile, 1)
    sel = abs(mkfdata["time"] - astrosattime) < 10
    earthx = np.median(mkfdata["posx"][sel]) * u.km
    earthy = np.median(mkfdata["posy"][sel]) * u.km
    earthz = np.median(mkfdata["posz"][sel]) * u.km
    earth = coo.SkyCoord(
        -earthx, -earthy, -earthz, frame="icrs", representation_type="cartesian"
    )
    earth = earth.transform_to("fk4")
    ra, dec = earth.ra.value, earth.dec.value
    earth_dis = np.sqrt(earthz**2 + earthy**2 + earthx**2)
    earth_occult_angle = np.rad2deg(np.arcsin(con.R_earth / earth_dis))
    return ra, dec, earth_occult_angle


def plot_skymaps(prob, tname, plottitle, mkffile, maxprob, mapname, work_dir):
    """
    plotting the skymaps for use
    """
    mkfheader = fits.getheader(mkffile, 0)
    ra_point = mkfheader["RA_PNT"]
    dec_point = mkfheader["dec_PNT"]

    plt.figure(figsize=(12, 12))
    ax = plt.axes(projection="astro hours mollweide")
    ax.imshow_hpx(prob, cmap="cylon")
    ax.plot(
        ra_point,
        dec_point,
        "o",
        transform=ax.get_transform("world"),
        label="AstroSat Pointing",
    )
    ax.plot(
        max_prob.ra,
        max_prob.dec,
        "+",
        transform=ax.get_transform("world"),
        label="Map Maxima",
    )
    plt.title(f"{plottitle}")
    plt.grid()
    plt.legend()
    plt.savefig(
        f"{work_dir}/{tname}/Products/{mapname}_skymap_asat.pdf",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close()


parser = argparse.ArgumentParser()
parser.add_argument("name", help="Name of the Transient", type=str)
parser.add_argument("time", help="UTC Time of transient", type=str)
parser.add_argument("map", help="Location to the skymap", type=str)
parser.add_argument(
    "--code_dir",
    help="Full path to the code directory of fluxlimits codes, default=/home/czti/CZTI-fast-transients/fluxlimit_codes/",
    type=str,
    default="/home/czti/CZTI-fast-transients/fluxlimit_codes/",
)
parser.add_argument(
    "--work_dir",
    help="Full path to the working directory, default=/home/czti/transient_search/",
    type=str,
    default="/home/czti/transient_search/",
)
parser.add_argument(
    "--gcn", help="Whether to generate a GCN or not", type=str, default="yes"
)


# parser.add_argument('--version', default=0, help='Skymap version', type=int)
args = parser.parse_args()

# Generate the Skymaps
name = args.name

mjd_t0 = Time(55197.00, format="mjd")
trigtime = Time(args.time)
czti_time = (trigtime - mjd_t0).sec

# if "multi" in args.map:
#     skymap = read_sky_map(args.map, moc=True)
# else:
skymap = read_sky_map(args.map)
work_dir = args.work_dir
try:
    mkffile = glob.glob(f"{work_dir}/{name}/Transient_Orbit_Files/*mkf")[0]
except IndexError:
    print("Check mkf")

# Get the angle table
hpmap = skymap[0]
pixmax = np.argmax(hpmap)
dec_max, ra_max = hp.pix2ang(hp.get_nside(hpmap), pixmax)
dec_max = np.pi / 2 - dec_max
max_prob = coo.SkyCoord(ra=ra_max * u.rad, dec=dec_max * u.rad, frame="icrs")
ra = np.rad2deg(ra_max)
dec = np.rad2deg(dec_max)
code_dir = args.code_dir

npix = len(skymap[0])
prob = skymap[0]
nside = hp.npix2nside(npix)
earth_ra, earth_dec, occult_angle = get_earth_location(int(czti_time), mkffile)
ipix = hp.ang2pix(nside, earth_ra, earth_dec, lonlat=True)
ivec = hp.pix2vec(nside, ipix)
occult_mask = hp.query_disc(nside, ivec, np.deg2rad(occult_angle.value))
prob[occult_mask] = np.nan
coverage = np.sum(prob[np.where(prob > 0)])
coverage = np.round(coverage, 2) * 100
print(f"Coverage of {name} is {coverage}")

skymap_name = args.map.split("/")[-1]
mapname = f"{name}_{skymap_name}"

plot_skymaps(
    prob,
    name,
    f"{name} as seen by AstroSat - (Prob covered: {coverage}%)",
    mkffile,
    max_prob,
    mapname,
    work_dir,
)


print(f"python {code_dir}/All_angles.py {mkffile} {ra} {dec} {trigtime} --out {name}")
subp.call(
    f"python {code_dir}/All_angles.py {mkffile} {ra} {dec} {trigtime} --out {name}",
    shell=True,
)

if args.gcn == "yes":
    # Call the GCN generation code
    print(f"python {code_dir}/gcn_gen.py {name} {'BNS'} {skymap_name}")
    subp.call(
        f"python {code_dir}/gcn_gen.py {name} {'BNS'} {skymap_name}",
        shell=True,
    )
