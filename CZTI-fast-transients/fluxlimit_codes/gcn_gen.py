#! /home/czti/miniconda3/bin/python
from astropy.table import Table, Column
from astropy.io import ascii
import numpy as np
import warnings
import argparse

parser = argparse.ArgumentParser()
parser.add_argument("name", help="Name of the Transient", type=str)
parser.add_argument("type", help="Type of transient", type=str)
parser.add_argument(
    "skymap", help="Type of Skymap used, b for bayestar, lal for LALInference", type=str
)
parser.add_argument("--version", default=0, help="Skymap version", type=int)
args = parser.parse_args()

if args.type == "Burst":
    event_type = "Burst"
    event_type_full = "Unmodelled Burst"
else:
    event_type = "Merger"
    event_type_full = f"{args.type} Merger"


event_name = args.name

if args.skymap == "b":
    skymap = f"bayestar.fits.gz,{args.version}"
elif args.skymap == "lal":
    skymap = f"LALInference.fits.gz,{args.version}"
else:
    skymap = f"{args.skymap}"

angles = Table.read(f"{args.name}_table_angles.txt", format="ascii")
time = angles["Time in UT"][0]
theta = angles["Theta"][0]
nom_ra = angles["Nominal theta"][0]
nom_dec = angles["Nominal phi"][0]
ra_hms, ra_dd = nom_ra.split("(")
dec_dms, dec_dd = nom_dec.split("(")
ra_h, ra_m, ra_s = [float(i) for i in ra_hms.split(":")]
dec_d, dec_m, dec_s = [float(i) for i in dec_dms.split(":")]

ra_hms = "{:02.0f}:{:02.0f}:{:04.1f}".format(ra_h, ra_m, ra_s).strip(" ")
dec_dms = "{:02.0f}:{:02.0f}:{:04.1f}".format(dec_d, dec_m, dec_s).strip(" ")
ra_dd = "{:7.4f}".format(15 * (ra_h + ra_m / 60 + ra_s / 3600)).strip(" ")
dec_dd = "{:7.4f}".format(
    abs(dec_d) / dec_d * (abs(dec_d) + dec_m / 60 + dec_s / 3600)
).strip(" ")

earth_trans_angle = angles["Earth_transient_angle"][0]

with warnings.catch_warnings():
    warnings.filterwarnings(
        "ignore"
    )  # precision warning since there are very small values in the probability column
    probability = Table.read("../Limits/Massmodel_map_visible.txt", format="ascii")[
        "Probability"
    ].sum()

print(f"Probability = {probability}")
flux_tab = Table.read("../Limits/Fluxlimits_integrated.txt", format="ascii")
flux_tab_1 = np.array(flux_tab[flux_tab["alpha"] == -1.0]["flux_integrated"])


subject = f"LIGO/Virgo {event_name}: AstroSat CZTI upper limits"

with warnings.catch_warnings():
    warnings.filterwarnings("ignore")
    text = (
        f"LIGO/Virgo/KAGRA {event_name}: AstroSat CZTI non-detection and upper limits\n\n"
        f"G. Waratkar (IITB), V. Bhalerao (IITB), D. Bhattacharya (Ashoka University/IUCAA), A. R. Rao (TIFR), S. Vadawale (PRL) report on behalf of the AstroSat CZTI collaboration:\n\n"
        f"We have carried a search for X-ray candidates in Astrosat CZTI data in a 100 sec window around the trigger time of the event {event_name} (UTC {time[:-4]}, GraceDB event). We use the {skymap} map (https://gracedb.ligo.org/api/superevents/{event_name}/files/{skymap}) for our analysis. CZTI is a coded aperture mask instrument that has considerable effective area for about 29% of the entire sky, but is also sensitive to brighter transients from the entire sky. At the time of the {event_type.lower()}, Astrosat's nominal pointing is RA,DEC = {ra_hms}, {dec_dms} ({ra_dd},{dec_dd}), which is ~{round(theta):2.0f} deg away from the maximum probability location{['.', ', which severely reduces the effective area of CZTI.'][abs(theta-90)<20]} At the time of the {event_type.lower()} event, the Earth-satellite-transient angle corresponding to maximum probability location is ~{round(earth_trans_angle):2.0f} deg and hence {['is', 'is not'][earth_trans_angle>65.3]} occulted by Earth in satellite's frame. In a time interval of 100 sec around the event, the region of the localisation map which is not occulted by Earth in the satellite's frame has a total probability of {np.round(probability, 2)} ({probability*100:2.0f}%).\n\n"
        f"CZTI data were de-trended to remove orbit-wise background variation. We then searched data from the four independent, identical quadrants to look for coincident spikes in the count rates. Searches were undertaken by binning the data in 0.1s, 1s, and 10s respectively. Statistical fluctuations in background count rates were estimated by using data from 10 (+-5) neighbouring orbits. We selected confidence levels such that the probability of a false trigger in a 100 sec window is 10^-4. We do not find any evidence for any hard X-ray transient in this window, in the CZTI energy range of 20-200 keV.\n\n"
        f"We use a detailed mass model of the satellite to calculate the direction-dependent instrument response for points in the visible sky. We then assume the source is modelled as a power law with photon index alpha = -1, and convert our count rate upper limits to direction-dependent flux limits. We obtain the following upper limits for source flux in the 20-200 keV band by taking a probability weighted mean over the visible sky:\n\n"
        f"0.1 s: flux limit= {flux_tab_1[0]:2.2e} ergs/cm^2/s; fluence limit = {flux_tab_1[0]*0.1:2.2e} ergs/cm^2\n"
        f"1.0 s: flux limit= {flux_tab_1[1]:2.2e} ergs/cm^2/s; fluence limit = {flux_tab_1[1]*1.0:2.2e} ergs/cm^2\n"
        f"10.0 s: flux limit= {flux_tab_1[2]:2.2e} ergs/cm^2/s; fluence limit = {flux_tab_1[2]*10.0:2.2e} ergs/cm^2\n\n"
        f"CZTI is built by a TIFR-led consortium of institutes across India, including VSSC, URSC, IUCAA, SAC, and PRL. The Indian Space Research Organisation funded, managed, and facilitated the project.\n\n"
        f"CZTI GRB detections are reported regularly on the payload site at:\n"
        f"http://astrosat.iucaa.in/czti/?q=emgw"
    )

with open(f"{event_name}_{skymap}_GCN.txt", "w") as f:
    f.write(text)
f.close()

print(subject)
print(text)
