#!/usr/bin/env python3.5

from astropy.table import Table, Column
import astropy.units as u
from astropy.coordinates import SkyCoord, get_sun
from astropy.time import Time
import numpy as np
import subprocess as subp
import os
import glob
import argparse
from astropy.io import fits
from get_orbits import find_orbits
import sqlite3
from asimov import visualize, isSAA
from datetime import datetime, timedelta, timezone
import requests
import re


def remove_files(outname, work_dir):
    announce("Deleting extra files")
    path = os.path.join(work_dir, outname)
    try:
        transient_orbit_files_dir = os.path.join(path, "Transient_Orbit_Files")
        neighbouring_orbit_files_dir = os.path.join(path, "Neighbouring_Orbit_Files")
        
        if os.path.exists(transient_orbit_files_dir):
            print("Deleting directory ", transient_orbit_files_dir)
            subp.call(f"rm -rf {transient_orbit_files_dir}", shell=True)
        
        if os.path.exists(neighbouring_orbit_files_dir):
            print("Deleting directory ", neighbouring_orbit_files_dir)
            subp.call(f"rm -rf {neighbouring_orbit_files_dir}", shell=True)
        
        print("Deletion successful")
    except:
        print("Deletion Unsuccessful  :(")


def date(args):
    """
    Obsid is generally specified as YYYYMMDD. Fucntion that extracts this form time
    """
    date = args.time.split("T")[0]
    time = args.time.split("T")[1]

    t = Time(args.time, scale="utc", out_subfmt="date").value
    obsid = int(t.replace("-", ""))

    return obsid, date, time


def dm_time_correction(args):
    """
    Whenever DM is supplied, the time is corrected for the delay in X-ray to radio
    pulse arrival time.
    """
    time = Time(args.time, format="isot", scale="utc")
    dm = args.dm
    freq = args.rfreq
    delta_t = 4.15e-3 * dm / (freq / 1000) ** 2
    return (time - delta_t * u.second).isot


def level1(files):
    """
    Function giving path for level1 files
    """
    level1_path = []
    for i in files:
        level1_path.append(i.replace("level2", "level1"))

    return level1_path


def theta_phi_to_thetax_thetay(theta, phi):
    """
    Converts theta, phi to thetax, thetay.
    """
    theta = np.deg2rad(theta)
    phi = np.deg2rad(phi)
    cz = np.cos(theta)
    cx = np.sin(theta) * np.cos(phi)
    cy = np.sin(theta) * np.sin(phi)
    thetax = np.rad2deg(np.arctan2(cx, cz))
    thetay = np.rad2deg(np.arctan2(cy, cz))
    return thetax, thetay


def grid_point(angles):
    """
    Gives the nearest CZTI grid point to the transient
    """
    req_theta = float(angles["Theta"])
    req_phi = float(angles["Phi"])
    theta_li = np.array(
        Table.read("/home/czti/Massmodel_v5/v5_thetas.txt", format="ascii")[
            "Theta"
        ]
    )
    phi_li = np.array(
        Table.read("/home/czti/Massmodel_v5/v5_phis.txt", format="ascii")["Phi"]
    )
    err_theta = abs(theta_li - req_theta)
    err_phi = abs(phi_li - req_phi)
    tot_error = err_phi + err_theta
    index = np.where(tot_error == np.min(tot_error))

    th = "{:06.2f}".format(theta_li[index][0])
    ph = "{:06.2f}".format(phi_li[index][0])

    thx, thy = theta_phi_to_thetax_thetay(theta_li[index][0], phi_li[index][0])

    name = "T" + th + "_P" + ph

    tab = Table(
        names=[
            "#Massmodel_Grid_Thetax",
            "Massmodel_Grid_Thetay",
            "Massmodel_Grid_Theta",
            "Massmodel_Grid_Phi",
        ]
    )
    tab.add_row([thx, thy, theta_li[index][0], phi_li[index][0]])
    tab.write("../Limits/Massmodel_map.txt", format="ascii", delimiter="\t", overwrite=True)

    return th, ph, name


def resample(tbin, patch):
    """
    Calculates probabilty averaged integrated flux over a given sky patch
    """
    flux = []
    prob = []
    thx = []
    thy = []
    flux_tab = Table.read("../Products/tbin_{t}_Fluxlimit.txt".format(t=tbin), format="ascii") #change path
    req_thx = np.round(np.array(patch["Massmodel_Grid_Thetax"]), 2)
    req_thy = np.round(np.array(patch["Massmodel_Grid_Thetay"]), 2)
    for i in range(len(patch)):
        try:
            tab_temp = flux_tab[flux_tab["ThX"] == req_thx[i]]
            tab_final = tab_temp[tab_temp["ThY"] == req_thy[i]]
            flux.append(tab_final["Flux"][0])
            thx.append(tab_final["ThX"][0])
            thy.append(tab_final["ThY"][0])
            prob.append(patch["Probability"][i])
        except IndexError:
            continue
    flux_tab.remove_columns(flux_tab.colnames)
    flux_tab.add_column(Column(thx), name="Thetax")
    flux_tab.add_column(Column(thy), name="Thetay")
    flux_tab.add_column(Column(flux), name="Flux")
    flux_tab.add_column(Column(prob), name="Probability")

    flux_tab.write(
        "../Products/tbin_{t}_Fluxlimit.txt".format(t=tbin),
        format="ascii",
        delimiter="\t",
        overwrite=True,
    )

    flux = np.array(flux)
    prob = np.array(prob)
    flux_integrated = np.sum(flux * prob) / np.sum(prob)

    return flux_integrated


def check_and_add_header(directory):
    """
    Checks whether all files in the folder have correct header
    and adds it wherever needed
    """
    all_bclivetime = sorted(glob.glob(directory + "/*bc_livetime.fits"))
    for ltfile in all_bclivetime:
        hdul = fits.open(ltfile)
        hdr = hdul[0].header
        if "LV_BINSIZE" not in hdr:
            print("Header Keyword Missing")
            hdr["LV_BINSIZE"] = 1.0
            hdul.writeto(ltfile, overwrite=True)
            print("Missing Header Keyword Added")
        else:
            hdul.close()
            # print('Header already present - moving to the next file')
            continue


def announce(text):
    """
    Printing in such a way that the text supplied stands out
    """
    print("-----------------------------------------------")
    print(text)
    print("-----------------------------------------------\n")


def check_saa(triggertime, orbits, name):
    """
    Checking whether the triggertime for the transient falls in the SAA window or not.
    Currently this function checks whether there are any counts in the CZT detector within a 2s window of the trigger time.
    """
    mkffile = glob.glob(f"Transient_Orbit_Files/*{orbits[0]}*.mkf")[0]
    mkf = fits.getdata(mkffile, 1)
    t = int(triggertime)
    arr = mkf["Q1_VetoCounter"][(mkf["TIME"] > t - 20) & (mkf["TIME"] < t + 20)]
    diff = arr[1:] - arr[:-1]
    percentage = len(diff[diff == 0.0]) * 100 / len(diff)
    print(f"Percentage of zero counts in the 40s window around the trigger time: {percentage}")
    if (len(diff[diff == 0.0]) * 100 / len(diff)) > 50:
        f = open(f"{name}_SAA_strikes_again.txt", "w+")
        f.write("This transient happened when CZTI was in SAA\n")
        f.write(f"Trigger time used for this {triggertime}")
        f.close()
        return True
    else:
        return False


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="""

        For a transient with temporal and spatial parameters given, estimates if the transient
        is visible or earth occulted, then generates light curves and finally if there is no 
        detection calculates the upper limit on the transient flux.
        """
    )

    parser.add_argument(
        "outname",
        type=str,
        help="Name of the directory in which output files are stored eg FRB180204",
    )
    parser.add_argument(
        "time", help="Pulse arrival time in UTC eg 2017-01-01T00:00:00", type=str
    )
    parser.add_argument(
        "--ra",
        type=str,
        help="Right Ascension of the transeint eg : 322.07 or 10:22:30, default=None",
        default="",
    )
    parser.add_argument(
        "--dec",
        type=str,
        help="Declination of the transeint eg : 322.07 or -07:25:30, default=None",
        default="",
    )
    parser.add_argument(
        "--bayestar_file",
        help="Path for the LIGO bayestar fits file, default=None",
        default=None,
    )
    parser.add_argument(
        "--nature",
        help="Specify the nature of the transient, should be one of FRB/GRB/GW, default=GRB",
        type=str,
        default="GRB",
    )
    parser.add_argument(
        "--forest",
        type=str,
        help="Name of the individual burst - to be used on the lightcurves",
        default=None,
    )
    parser.add_argument(
        "--rfreq",
        help="radio pulse frequency in MHz, default=1400",
        type=float,
        default=1400,
    )
    parser.add_argument(
        "--dm",
        help="Dispersion Measure of the source, default=0.0",
        type=float,
        default=0.0,
    )
    parser.add_argument("--fwhm", type=float, help="FWHM in msec of FRB")
    parser.add_argument("--rflux", help="radio flux in Jy", type=float)
    parser.add_argument("--rfluence", help="radio fluence in Jy msec", type=float)
    parser.add_argument(
        "--limits",
        help="Flag to calculate upper limits for flux, default=No",
        type=str,
        default="no",
    )
    parser.add_argument(
        "--work_dir",
        help="Full path to the working directory, default=/home/czti/transient_search/",
        type=str,
        default="/home/czti/transient_search/",
    )
    parser.add_argument(
        "--code_dir",
        help="Full path to the code directory of fluxlimits codes, default=/home/czti/CZTI-fast-transients/fluxlimit_codes/",
        type=str,
        default="/home/czti/CZTI-fast-transients/fluxlimit_codes/",
    )
    parser.add_argument(
        "--rm",
        help="Flag to remove all of the downloaded L2 files, default=yes",
        type=str,
        default="yes",
    )
    parser.add_argument(
        "--download",
        help="Flag if any download needs to happen or not, default=yes",
        type=str,
        default="yes",
    )
    parser.add_argument(
        "--procCZTI",
        help="Reprocess CZTI Pipelinem, default=yes",
        type=str,
        default="yes",
    )
    parser.add_argument(
        "--procBKG",
        help="Reprocess bkgclean pipeline, default=yes",
        type=str,
        default="yes",
    )
    parser.add_argument(
        "--forcel1",
        help="Force processing through L1 data download, default=no",
        type=str,
        default="no",
    )
    parser.add_argument(
        "--logfile",
        help="Generating log file for metadata of transient, default=yes",
        type=str,
        default="yes",
    )


    args = parser.parse_args()

    mdb = sqlite3.connect("/home/czti/transient_search/motherload")
    cur = mdb.cursor()
    cur.execute(
        f"""INSERT OR IGNORE INTO trigger_events(trigger_id,ra,dec,ttime,nature,byf,rfreq,fwhm,rflux) VALUES ("{args.outname}","{args.ra}","{args.dec}","{args.time}","{args.nature}","{args.bayestar_file}","{args.rfreq}","{args.fwhm}","{args.rflux}") """
    )
    cur.execute(
        f"""INSERT OR IGNORE INTO triggers(trigger_id) VALUES ("{args.outname}")"""
    )
    mdb.commit()
    mdb.close()

    if args.nature == "GW":
        if args.bayestar_file is None:
            print("Really bad sense of humour asking for GW analysis without a skymap")
        else:
            bayestar = args.bayestar_file

    if args.nature == "FRB":
        event_utc = dm_time_correction(args)
    else:
        event_utc = args.time

    args.time = event_utc

    mjd_t0 = Time(55197.00, format="mjd")
    trigtime = Time(args.time)
    czti_time = (trigtime - mjd_t0).sec

    if args.nature == "FRB":
        tmin = int(czti_time) - 10
        tmax = int(czti_time) + 10
    else:
        tmin = int(czti_time) - 100
        tmax = int(czti_time) + 100

    if args.nature == "FRB":
        tbin = [0.01, 0.1, 1.0]
    else:
        tbin = [0.1, 1.0, 10.0]

    announce("Reading the transient parameters")
    work_dir = args.work_dir
    code_dir = args.code_dir
    if not os.path.isdir(
        "{work_dir}/{name}".format(work_dir=work_dir, name=args.outname)
    ):
        os.mkdir("{work_dir}/{name}".format(work_dir=work_dir, name=args.outname))
    obsid, date, time = date(args)

    if args.forest == None:
        lc_name = args.outname
    else:
        lc_name = args.forest

    announce(
        "Changing the work directory to {work_dir}/{name}".format(
            work_dir=work_dir, name=args.outname
        )
    )
    os.chdir("{work_dir}/{name}".format(work_dir=work_dir, name=args.outname))
    # if not os.path.isdir("Event_files"):
    #     os.mkdir("Event_files")
    if not os.path.isdir("Transient_Orbit_Files"):
        os.mkdir("Transient_Orbit_Files")
    
    if not os.path.isdir("Products"):
        os.mkdir("Products")

    # Finding the orbit(s) of the transient
    try:
        # print('Trying to find orbits')
        event_obs, _ = find_orbits(args.time, args.work_dir)
        print(f"Event Obs: {event_obs}")
    except:
        # print('Orbits not being fetched')
        announce("Running ASIMOV")
        # Data not been downloaded yet
        if args.ra != "" and args.dec != "":
            _, eo, saa = visualize(
                Time(args.time, format="isot", scale="utc"),
                float(args.ra),
                float(args.dec),
                figSavePath=f"{work_dir}/{args.outname}/asimov.png",
            )
            announce("Generated ASIMOV plot")
        else:
            # Generates no plots
            saa = isSAA(Time(args.time, format="isot", scale="utc"))
            eo = None
        mdb = sqlite3.connect("/home/czti/transient_search/motherload")
        cur = mdb.cursor()
        cur.execute(
            f"""INSERT OR IGNORE INTO asimov(trigger_id,ra,dec,time,asimovEO, asimovSAA) VALUES ("{args.outname}","{args.ra}","{args.dec}","{args.time}","{eo}","{saa}") """
        )
        cur.execute(
            f"""INSERT OR IGNORE INTO triggers(trigger_id) VALUES ("{args.outname}")"""
        )
        mdb.commit()
        mdb.close()
        announce("Updated ASIMOV db")
        remove_files(args.outname, work_dir)
        raise SystemExit

    orbits = []
    for i, obsid in enumerate(event_obs):
        orbits.append(event_obs[i].split("_")[-1])
    print(f"Orbits: {orbits}")

    announce("Finding the orbit in which event happened ... this might take time")
    # if args.download == "yes":
    command = f"python {code_dir}/get_orbits.py {args.time} {args.outname} --event --download --work_dir {work_dir} --code_dir {code_dir} --checknas no --only_mkf"
    print(command)
    subp.call(command, shell=True)
    try:
        mkf = glob.glob(
        work_dir + "/" + args.outname + "/Transient_Orbit_Files/*" + orbits[0] + "*.mkf"
        )[0]
        check_and_add_header(work_dir + "/" + args.outname + "/Transient_Orbit_Files/")
        print("MKF::", mkf)
    except IndexError:
        print("No Data Found. Exiting the pipeline.")
        remove_files(args.outname, work_dir)
        # raise SystemExit

    # if args.download == "yes":
    announce("Checking whether CZTI is in SAA or not during this transient burst")
    is_saa = check_saa(czti_time, orbits, lc_name)
    if is_saa:
        announce(
            "We are relaxing in SAA for this transient again. \n \
            Consider adding this transient to the online sheet if it is an important transient"
        )
        remove_files(args.outname, work_dir)
        raise SystemExit
    else:
        announce(
            f"Rejoice oh {args.outname} - you are among the chosen ones to be not in SAA"
        )       
            
    if args.ra != "":
        angles = SkyCoord(
            "{ra} {dec}".format(ra=args.ra, dec=args.dec), unit=(u.degree, u.degree)
        )
        ra_source = angles.ra.value
        dec_source = angles.dec.value

        os.chdir("{work_dir}/{name}/Products".format(work_dir=work_dir, name=args.outname))
        print(
            f"python {code_dir}/All_angles.py {mkf} {ra_source} {dec_source} {args.time} --out {lc_name}"
        )
        subp.call(
            f"python {code_dir}/All_angles.py {mkf} {ra_source} {dec_source} {args.time} --out {lc_name}",
            shell=True,
        )
        announce("Calculating the source parameters in earth and body frame")
        tab_ang = Table.read(
        work_dir + "/" + args.outname + "/Products/" + lc_name + "_Angles.txt", format="ascii",)
        ang = {
            tab_ang["Parameter"][el]: tab_ang["Value"][el] for el in range(len(tab_ang))
        }
        print(ang["Is source visible"])
        if ang["Is source visible"] == "No":
            if args.nature == "GRB" or args.nature == "FRB":
                print("\nGood luck finding me !!! I am hiding behind Earth\n")
                subp.call(
                    f"mv {lc_name}_Angles.txt {lc_name}_Angles_EO.txt", shell=True
                )
                remove_files(args.outname, work_dir)
                raise SystemExit
            else:
                print("\nThe maximum probabilty location is hiding behing earth !!\n")
        
        announce("Calculating Sun's thetha and phi")
        sun_position = get_sun(trigtime)
        sun_ra = sun_position.ra.value
        sun_dec = sun_position.dec.value

        print(f"Sun's RA: {sun_ra}, DEC: {sun_dec}")

        sun_outname = "Sun"
        print(f"python {code_dir}/All_angles.py {mkf} {sun_ra} {sun_dec} {args.time} --out {sun_outname}")
        subp.call(
            f"python {code_dir}/All_angles.py {mkf} {sun_ra} {sun_dec} {args.time} --out {sun_outname}",
            shell=True,
                )   

    if args.logfile == "yes":
        # Fetching flare data
        announce("Fetching Flare data from NOAA and working on LOG File")
        url = "https://services.swpc.noaa.gov/json/goes/primary/xray-flares-7-day.json"
        response = requests.get(url)
        flare_data = response.json()
        flare_coincident = False  # Default to False

        def parse_timestamp(timestamp):
            timestamp = re.sub(r'Z$', '', timestamp)
            try:
                return datetime.strptime(timestamp, "%Y-%m-%dT%H:%M:%S.%f")
            except ValueError:
                return datetime.strptime(timestamp, "%Y-%m-%dT%H:%M:%S")

        args_time_dt = parse_timestamp(args.time)
        
        utc = timezone.utc if hasattr(timezone, 'utc') else timedelta(0)

        args_time_dt = datetime.strptime(args.time, "%Y-%m-%dT%H:%M:%S.%f")
        args_time_dt = args_time_dt.replace(tzinfo=timezone.utc) 

        current_utc_time = datetime.now(timezone.utc)

        # Check if the event is older than 7 days
        if current_utc_time - args_time_dt > timedelta(days=7):
            # Calling solarflare.py if event is older than 7 days
            subp.call(f"python {code_dir}/solarflare.py {args.time} {args.outname} --work_dir {work_dir}", shell=True
            )
        else:
            # Checking if args.time falls between any flare event
            flare_coincident = False
            for flare in flare_data:
                begin_time_dt = datetime.strptime(flare["begin_time"], "%Y-%m-%dT%H:%M:%SZ")
                end_time_dt = datetime.strptime(flare["end_time"], "%Y-%m-%dT%H:%M:%SZ")
                
                if begin_time_dt <= args_time_dt <= end_time_dt:
                    flare_coincident = True
                    flare_details = flare
                    print("Flare coincides with event time.")
                    print("Flare details:", flare_details)
                    break

            if not flare_coincident:
                print("No coincident flare found within the 7-day NOAA data.")
        os.chdir(f"{work_dir}/{args.outname}")
        announce("Generating log file with event details")

        
        log_file_path = os.path.join(work_dir, args.outname, "event_log.txt")
        if not os.path.exists(log_file_path):
            with open(log_file_path, "w") as log_file:
                log_file.write("Event Log\n")
                log_file.write("---------\n")

        with open(log_file_path, "a") as log_file:
            
            run_time = datetime.now()
            user = os.environ["USER"]
            log_file.write(f"User: {user}\n")
            log_file.write(f"Time of run (UTC): {run_time}\n")
            log_file.write(f"Event ID: {args.outname}\n")
            log_file.write(f"Trigger Time: {args.time}\n")
            log_file.write(f"Arguments passed to AT script:\n")
            log_file.write(f"  - RA: {args.ra}\n")  
            log_file.write(f"  - DEC: {args.dec}\n")
            log_file.write(f"  - Nature: {args.nature}\n")
            log_file.write(f"  - Bayestar file: {args.bayestar_file}\n")
            log_file.write(f"  - ASTROSAT time: {czti_time}\n")
            log_file.write(f"  -- Work directory: {work_dir}\n")
            log_file.write(f"  -- Code directory: {code_dir}\n")
            log_file.write(f"  -- Remove files status: {args.rm}\n")
            log_file.write(f"  -- Download: {args.download}\n")
            log_file.write(f"  -- Process CZTI: {args.procCZTI}\n")
            log_file.write(f"  -- Process BKG: {args.procBKG}\n")
            
            angles_file = f"{args.work_dir}/{args.outname}/Products/{args.outname}_Angles.txt"
            if os.path.exists(angles_file):
                tab_ang = Table.read(angles_file, format="ascii")
                theta = tab_ang[tab_ang["Parameter"] == "Theta"]["Value"]
                phi = tab_ang[tab_ang["Parameter"] == "Phi"]["Value"]
                log_file.write(f"Theta: {theta[0] if len(theta) > 0 else 'N/A'}\n")
                log_file.write(f"Phi: {phi[0] if len(phi) > 0 else 'N/A'}\n")
            else:
                log_file.write("Theta: N/A\n")
                log_file.write("Phi: N/A\n")

            sun_angles_file = f"{args.work_dir}/{args.outname}/Products/Sun_Angles.txt"
            if os.path.exists(sun_angles_file):
                tab_sun_ang = Table.read(sun_angles_file, format="ascii")
                sun_theta = tab_sun_ang[tab_sun_ang["Parameter"] == "Theta"]["Value"]
                sun_phi = tab_sun_ang[tab_sun_ang["Parameter"] == "Phi"]["Value"]
                log_file.write(f"Sun Theta: {sun_theta[0] if len(sun_theta) > 0 else 'N/A'}\n")
                log_file.write(f"Sun Phi: {sun_phi[0] if len(sun_phi) > 0 else 'N/A'}\n")
            else:
                log_file.write("Sun Theta: N/A\n")
                log_file.write("Sun Phi: N/A\n")
            if flare_coincident:
                log_file.write(f"Flare coincident with the event.\n")
                log_file.write(f"  - Flare Begin Time: {flare_details['begin_time']}\n")
                log_file.write(f"  - Flare End Time: {flare_details['end_time']}\n")
            else:
                if datetime.now(timezone.utc) - args_time_dt > timedelta(days=7):
                    log_file.write("Event is older than 7 days; flare data must be checked manually.\n")
                else:
                    log_file.write("No flare coincident with the event.\n")

            
        mdb = sqlite3.connect("/home/czti/grb_search/all_gcn_kafka_alerts")
        cur = mdb.cursor()
        cur.execute(
                """
                SELECT mission, url 
                FROM notices 
                WHERE (? - 30.0 < astrosat_time) AND (astrosat_time < ? + 30.0) 
                ORDER BY astrosat_time;
                """,
                (czti_time, czti_time)
            )

        notice_list = cur.fetchall()

        mdb.close()

        with open(log_file_path, "a") as log_file:
            for mission, url in notice_list:
                log_file.write(f"Mission: {mission}, URL: {url}\n")
            log_file.write("--------------------")
            log_file.write("\n\n")
        


    if args.procCZTI == "yes":
        command = f"python {code_dir}/get_orbits.py {args.time} {args.outname} --event --download --work_dir {work_dir} --code_dir {code_dir} --checknas no"
        print(command)
        subp.call(command, shell=True)
        for orbit in orbits:
            if (
                len(
                    glob.glob(
                        f"{work_dir}/{args.outname}/Transient_Orbit_Files/*{orbit}*quad_clean.evt"
                    )
                )
                > 0
            ):
                announce(f"Already processed orbit {orbit}")
            else:
                announce("Executing default data reduction pipeline on event orbit")
            print(
                f"cd {work_dir}/{args.outname}/Transient_Orbit_Files;python {code_dir}/run_pipeline.py --orbit {orbit};cd -"
            )
            subp.call(
                f"cd {work_dir}/{args.outname}/Transient_Orbit_Files;python {code_dir}/run_pipeline.py --orbit {orbit} ;cd -",
                shell=True,
            )
            announce(f"Successfully ran CZTI pipeline on the event orbit - {orbit}")

        products_dir = f"{work_dir}/{args.outname}/Products"

        os.makedirs(products_dir, exist_ok=True)

        os.chdir(f"{work_dir}/{args.outname}/Transient_Orbit_Files")

        files = glob.glob("*quad_clean.evt")
        files.sort()

        print(files, orbits)

        for i in range(len(files)):

            file = glob.glob(f"*{orbits[i]}*_quad_clean.evt")[0]
            file_path = os.path.abspath(file)
            announce(f"Creating Light Curves for {file} with tbin = {tbin}")
            for k in tbin:
                min_time = czti_time - k * 50
                max_time = czti_time + k * 50
                os.chdir(products_dir)
                command = (
                    f"python {code_dir}/trans_det.py {file_path} tbin_{lc_name}_{orbits[i]}_{k} "
                    f"--tbin {k} --tmin {min_time} --tmax {max_time} --tmark {czti_time}"
                )
                print(command)
                subp.call([command], shell=True)
                # Change back to the original directory
                os.chdir(f"{args.work_dir}/{args.outname}/Transient_Orbit_Files")
            for k in [1.0, 10.0]:
                min_time = czti_time - k * 50
                max_time = czti_time + k * 50
                os.chdir(products_dir)
                command = (
                    f"python {code_dir}/trans_det.py {file_path} tbin_{lc_name}_{orbits[i]}_{k} "
                    f"--lc_veto 'yes' --tbin {k} --tmin {min_time} --tmax {max_time} --tmark {czti_time}"
                )
                print(command)
                subp.call([command], shell=True)
                os.chdir(f"{args.work_dir}/{args.outname}/Transient_Orbit_Files")
            announce("Successfully plotted the Lightcurves & Spectrograms for the Transient")

    if args.limits == "no":
        if args.nature == "GW":
            announce("Making GW Products")

            os.chdir("{work_dir}/{name}/Products/".format(work_dir=work_dir, name=args.outname))
            command = f"python {code_dir}/gw_products.py {args.outname} {args.time} {bayestar} --gcn no --work_dir {work_dir} --code_dir {code_dir}"
            print(command)
            subp.call(command, shell=True)
            announce("Done!")

        if args.rm == "yes":

            nas_root = "/mnt/nas2_czti/czti/level2"
            mkf_dest_path = f"{nas_root}/{obsid}/czti/orbit/{orbit}/"
            quad_clean_dest_path = f"{mkf_dest_path}/modem0/"
            livetime_dest_path = quad_clean_dest_path

            os.makedirs(quad_clean_dest_path, exist_ok=True)
            os.makedirs(mkf_dest_path, exist_ok=True)

            # Moving mkf file
            mkffile = glob.glob(f"{work_dir}/{args.outname}/Transient_Orbit_Files/*.mkf")
            subp.call(f"mv {mkffile} {mkf_dest_path}", shell=True)

            # Moving quad_clean.evt file
            quad_clean_file = glob.glob(f"{work_dir}/{args.outname}/Transient_Orbit_Files/*.evt")
            subp.call(f"mv {quad_clean_file} {quad_clean_dest_path}", shell=True)

            # Moving bc_livetime.fits files
            livetime_file = glob.glob(f"{work_dir}/{args.outname}/Transient_Orbit_Files/*.fits")
            subp.call(f"mv {livetime_file} {livetime_dest_path}", shell=True)

            remove_files(args.outname, work_dir)
        raise SystemExit

    elif args.limits == "yes":
        announce("You have requested Upper limits for this transient")

        if not os.path.isdir("{work_dir}/{name}/Limits".format(work_dir=work_dir, name=args.outname)):  
            os.mkdir("{work_dir}/{name}/Limits".format(work_dir=work_dir, name=args.outname))

        if not os.path.isdir("{work_dir}/{name}/Neighbouring_Orbit_Files".format(work_dir=work_dir, name=args.outname)):  
            os.mkdir("{work_dir}/{name}/Neighbouring_Orbit_Files".format(work_dir=work_dir, name=args.outname))

        if args.nature != "GW" and (args.ra == "" or args.dec == ""):
            announce("Cannot find Upper limits without RA & DEC.")
            remove_files(args.outname, work_dir)
            raise SystemExit

        os.chdir("{work_dir}/{name}/Neighbouring_Orbit_Files/".format(work_dir=work_dir, name=args.outname))

        announce(
            "Finding out the preceding - 5 orbits to the event orbit... this might take time"
        )

        if args.download == "yes":
            os.chdir("{work_dir}/{name}/Neighbouring_Orbit_Files".format(work_dir=work_dir, name=args.outname))
            subp.call(
                f"python {code_dir}/get_orbits.py {args.time} {args.outname} --neighbour --work_dir {work_dir} --code_dir {code_dir} --checknas no",
                shell=True,
            )

        announce("Successfully downloaded all neighbouring orbits")

        check_and_add_header(f"{work_dir}/{args.outname}/Neighbouring_Orbit_Files/")

        if args.procCZTI == "yes" and args.forcel1 == "yes":
            announce("Executing CZTI pipeline on neighbouring orbit")
            os.chdir("{work_dir}/{name}/Neighbouring_Orbit_Files/".format(work_dir=work_dir, name=args.outname))
            subp.call(f"python {code_dir}/run_pipeline.py", shell=True)

            announce("CZTI Pipeline on Neighbouring orbits -> Done.")

        if args.procBKG == "yes":
            announce(
                "Setting up virtual environment and Executing bkgclean to get cut off count rates"
            )

            if args.nature == "FRB":
                os.chdir("{work_dir}/{name}/Limits".format(work_dir=work_dir, name=args.outname))
                subp.call(
                    f"python {code_dir}/vnv_bkgclean.py --nature FRB --code_dir {code_dir}",
                    shell=True,
                )
            else:
                os.chdir("{work_dir}/{name}/Limits".format(work_dir=work_dir, name=args.outname))
                subp.call(
                    f"python {code_dir}/vnv_bkgclean.py --code_dir {code_dir}",
                    shell=True,
                )

            announce("BKGclean run finished")

        if args.nature == "FRB" or args.nature == "GRB":
            os.chdir("{work_dir}/{name}/Products/".format(work_dir=work_dir, name=args.outname))
            tab_ang = Table.read(f"{lc_name}_Angles.txt", format="ascii")
            ang = {
                tab_ang["Parameter"][el]: tab_ang["Value"][el]
                for el in range(len(tab_ang))
            }
            announce("Finding the nearest grid point to the transient")
            grid_theta, grid_phi, gridpt = grid_point(ang)
            announce("The nearest grid point is {name}".format(name=gridpt))

            announce("Generating effective area files for {name}".format(name=gridpt))
            os.chdir("{work_dir}/{name}/".format(work_dir=work_dir, name=args.outname))
            subp.call(
                f"python {code_dir}/eff_area.py {args.outname} {grid_theta} {grid_phi}",
                shell=True,
            )

        if args.nature == "GW":
            announce("Running gridpoints LIGO script to generate ")
            subp.call(
                [
                    "python {code_dir}/gridpoints_LIGO.py {bay_file} {mkf} {time} --outpath {work_dir}/{name}/ --code_dir {code_dir}".format(
                        code_dir=code_dir,
                        work_dir=work_dir,
                        bay_file=bayestar,
                        mkf=mkf,
                        time=event_utc,
                        name=args.outname,
                    )
                ],
                shell=True,
            )

        patch = Table.read(
            "{work_dir}/{name}/Limits/Massmodel_map.txt".format(
                work_dir=work_dir, name=args.outname
            ),
            format="ascii",
        )

        announce("Calculating fluxlimits now")

        if args.nature == "GRB":
            os.chdir("{work_dir}/{name}/Limits/".format(work_dir=work_dir, name=args.outname))
            command = f"python {code_dir}/fluxlimits_iterate.py {args.time} {args.outname}"
            print(command)
            subp.call(command, shell=True)

        if args.nature == "FRB":
            if args.rflux is not None:
                os.chdir("{work_dir}/{name}/Limits/".format(work_dir=work_dir, name=args.outname))
                command = f"python {code_dir}/fluxlimits_iterate.py {args.time} {args.outname} -b {tbin[0]} -b {tbin[1]} -b {tbin[2]} --rfreq {args.rfreq*1e6} --rflux {args.rflux} --fwhm {args.fwhm}"
                print(command)
                subp.call(command, shell=True)
            elif args.rfluence is not None:
                os.chdir("{work_dir}/{name}/Limits/".format(work_dir=work_dir, name=args.outname))
                command = f"python {code_dir}/fluxlimits_iterate.py {args.time} {args.outname} -b {tbin[0]} -b {tbin[1]} -b {tbin[2]} --rfreq {args.rfreq*1e6} --rfluence {args.rfluence} --fwhm {args.fwhm}"
                print(command)
                subp.call(command, shell=True)
            else:
                announce("No radio information is given. Proceeding with non-iterative limits calculations")
                os.chdir("{work_dir}/{name}/Limits/".format(work_dir=work_dir, name=args.outname))
                command = f"python {code_dir}/fluxlimits_iterate.py {args.time} {args.outname} -b {tbin[0]} -b {tbin[1]} -b {tbin[2]}"
                print(command)
                subp.call(command, shell=True)


        if args.nature == "GW":
            os.chdir("{work_dir}/{name}/Limits/".format(work_dir=work_dir, name=args.outname))
            command = f"python {code_dir}/fluxlimits.py {args.time} {args.outname}"
            print(command)
            subp.call(command, shell=True)

            announce("Calculating integrated fluxlimits over the LIGO skymap")

            tab_itg_flux = Table(names=["tbin", "alpha", "flux_integrated"])

            for t in tbin:
                flux_int = resample(t, patch)
                tab_itg_flux.add_row([t, -1, flux_int])

            tab_itg_flux.write(
                "Fluxlimits_integrated.txt",
                format="ascii",
                delimiter="\t",
                overwrite=True,
            )

            announce("Making GW Products")

            os.chdir("{work_dir}/{name}/Products/".format(work_dir=work_dir, name=args.outname))

            command = f"python {code_dir}/gw_products.py {args.outname} {args.time} {bayestar} --work_dir {work_dir} --code_dir {code_dir}"
            print(command)
            subp.call(command, shell=True)
            announce("Done!")

        if args.rm == "yes":

            nas_root = "/mnt/nas2_czti/czti/level2"
            mkf_dest_path = f"{nas_root}/{obsid}/czti/orbit/{orbit}/"
            quad_clean_dest_path = f"{mkf_dest_path}/modem0/"
            livetime_dest_path = quad_clean_dest_path

            os.makedirs(quad_clean_dest_path, exist_ok=True)
            os.makedirs(mkf_dest_path, exist_ok=True)

            # Moving mkf file
            mkffile = glob.glob(f"{work_dir}/{args.outname}/Transient_Orbit_Files/*.mkf")
            subp.call(f"mv {mkffile} {mkf_dest_path}", shell=True)

            # Moving quad_clean.evt file
            quad_clean_file = glob.glob(f"{work_dir}/{args.outname}/Transient_Orbit_Files/*.evt")
            subp.call(f"mv {quad_clean_file} {quad_clean_dest_path}", shell=True)

            # Moving bc_livetime.fits files
            livetime_file = glob.glob(f"{work_dir}/{args.outname}/Transient_Orbit_Files/*.fits")
            subp.call(f"mv {livetime_file} {livetime_dest_path}", shell=True)

            remove_files(args.outname, work_dir)
        announce("Fluxlimits successfully calculated")
