import argparse
import csv
import subprocess
from astropy.time import Time
import sqlite3
import yaml
import os
import wget
import glob
import requests
from multiprocessing import Pool
import tqdm
import numpy as np
from slack_bot import cift_message

config_file = os.path.dirname(__file__) + "/config.yaml"
with open(config_file, "r") as f:
    config = yaml.safe_load(f)

ORBIT_HANDLER: str = f"{config['code_directory']}OrbitHandler.py"

parser = argparse.ArgumentParser(description="Run blind and triggered search scripts")
parser.add_argument(
    "--tstart", type=str, help="Start time for the blind search (ISO format)"
)
parser.add_argument(
    "--tend", type=str, help="End time for the blind search (ISO format)"
)
parser.add_argument(
    "--search",
    type=str,
    default=None,
    help="t for Triggered Search, b for Blind Search and both for Both Searches.",
)
parser.add_argument("--ncores", type=int, default=1, help="Number of cores")
args = parser.parse_args()


# FOR BLIND SEARCH
def process_orbits(orbit_name):
    command = ["python3", ORBIT_HANDLER, "--obsnames", orbit_name]
    subprocess.run(command)


if (
    args.search in ["b", "both"]
    and args.tstart not in [None, ""]
    and args.tend not in [None, ""]
):
    cift_message("RUNNING BLIND SEARCH...")
    tstart = Time(args.tstart, format="isot", scale="utc")
    tend = Time(args.tend, format="isot", scale="utc")

    obsnames = []
    try:
        print("Downloading the orbitinfo.csv file")
        orbitinfo_url = "https://web.iucaa.in/~astrosat/czti_dqr/orbitinfo.csv"
        # Uncomment to actually download:
        r = requests.get(orbitinfo_url)
        with open(config["orbitinfo"], "wb") as f:
            f.write(r.content)
    except:
        pass

    with open(config["orbitinfo"], "r") as f:
        reader = csv.DictReader(f)
        for row in reader:
            try:
                tstart_str = row["tstart"][:11] + row["tstart"][11:].replace("-", ":")
                tend_str = row["tend"][:11] + row["tend"][11:].replace("-", ":")
                orbit_tstart = Time(tstart_str, format="isot", scale="utc")
                orbit_tend = Time(tend_str, format="isot", scale="utc")
                if not (orbit_tstart > tend or orbit_tend < tstart):
                    obsnames.append(row["obsname"])
            except Exception as e:
                print(f"Error processing row {row}: {e}")
                continue

    if obsnames:
        obsnames_str = " ".join(obsnames)
        print(f"Running blind search for observations: {obsnames_str}")
        cift_message(
            f"Running blind search for {len(obsnames)} observation(s) {obsnames[0]}, {obsnames[1]} ... {obsnames[-1]}"
        )
        new_obsnames = obsnames[::-1]
        with Pool(args.ncores) as p:  # For parallel processing of data
            list(
                tqdm.tqdm(
                    p.imap_unordered(process_orbits, new_obsnames),
                    total=len(new_obsnames),
                    desc="Blind Search",
                )
            )
    else:
        print("No observations found in the specified time range for blind search.")
        cift_message(
            "No observations found in the specified time range for blind search."
        )


# FOR TRIGGERED SEARCH
def trigger_process(row):
    try:
        eventid, trigger_time_str, ra, dec, nature, astrosat_time = row

        if not eventid and not trigger_time_str:
            print(f"Skipping due to missing data: {row}")
            cift_message(f"Skipping due to missing data: {row}")
        triggertime = Time(trigger_time_str, format="isot", scale="utc").isot

        with open(YAML_PATH, "r") as f:
            trig_data = yaml.safe_load(f)
        trig_data["triggertime"] = triggertime
        trig_data["ra"] = float(ra) if ra else None
        trig_data["dec"] = float(dec) if dec else None
        trig_data["nature"] = "GW" if nature.lower() == "lvkn" else nature

        if trig_data["nature"] == "GW":
            print(f"Attempting skymap download for {eventid}...")
            cift_message(f"Attempting skymap download for {eventid}...")
            skymapsd = []
            event_dir = os.path.join(SKYMAP_DIR, eventid)
            os.makedirs(event_dir, exist_ok=True)
            try:
                wget.download(
                    f"https://gracedb.ligo.org/api/superevents/{eventid}/files/bayestar.multiorder.fits,0",
                    event_dir,
                )
                skymapsd = glob.glob(f"{event_dir}/*fits*")
            except:
                try:
                    wget.download(
                        f"https://gracedb.ligo.org/api/superevents/{eventid}/files/cwb.multiorder.fits,0",
                        event_dir,
                    )
                    skymapsd = glob.glob(f"{event_dir}/*fits*")
                except:
                    print(
                        f"Failed to download both bayestar and cwb skymaps for {eventid}."
                    )
                    cift_message(
                        f"Failed to download both bayestar and cwb skymaps for {eventid}."
                    )
            if skymapsd:
                skymap = skymapsd[0]
                trig_data["skymap"] = skymap
                print(f"Skymap downloaded and set: {skymap}")
                cift_message(f"Skymap downloaded and set: {skymap}")
            else:
                print(f"No skymap available for {eventid}, skipping...")
                cift_message(f"No skymap available for {eventid}, skipping...")

        with open(YAML_PATH, "w") as f:
            yaml.dump(trig_data, f)
        print(
            f"Updated triggered.yaml with: {triggertime}, RA: {ra}, DEC: {dec}, Nature: {trig_data['nature']}"
        )
        cift_message(
            f"Updated triggered.yaml with: {triggertime}, RA: {ra}, DEC: {dec}, Nature: {trig_data['nature']}"
        )
        # Run OrbitHandler
        command = ["python3", ORBIT_HANDLER, "--triggertime", triggertime]
        print(f"Running command: {' '.join(command)}")
        subprocess.run(command)

    except Exception as e:
        print(f"Error processing row {row}: {e}")


if (
    args.search in ["t", "both"]
    and args.tstart not in [None, ""]
    and args.tend not in [None, ""]
):
    cift_message("RUNNING TRIGGERED SEARCH...")
    trig_tstart = Time(args.tstart, format="isot", scale="utc")
    trig_tend = Time(args.tend, format="isot", scale="utc")

    DB_PATH: str = config["kafka_db"]
    YAML_PATH: str = config["trigger_yaml"]
    SKYMAP_DIR: str = config["skymap"]

    conn = sqlite3.connect(DB_PATH)
    cursor = conn.cursor()

    # Query entries between trig_tstart and trig_tend using 'time' column (ISO strings)
    cursor.execute(
        """
        SELECT event_ID, time, ra, dec, nature, astrosat_time
        FROM notices
        WHERE time >= ? AND time <= ?
    """,
        (trig_tstart.isot, trig_tend.isot),
    )

    rows_data = cursor.fetchall()
    entries_to_remove = []  # To remove redundant triggers within 100sec time frame
    for i in range(len(rows_data) - 1):
        if rows_data[i + 1][5] - rows_data[i][5] <= 100:
            entries_to_remove.append(i + 1)
    rows = [val for idx, val in enumerate(rows_data) if idx not in entries_to_remove]

    with Pool(args.ncores) as p:  # For parallel processing of data
        list(
            tqdm.tqdm(
                p.imap_unordered(trigger_process, rows),
                total=len(rows),
                desc="Triggered Search",
            )
        )
    conn.close()

    # Adding coincidences in the database
    tdb = config["triggered_db"]
    bdb = config["db"]

    tconn = sqlite3.connect(tdb)
    bconn = sqlite3.connect(bdb)
    tcur = tconn.cursor()
    bcur = bconn.cursor()

    bcur.execute("SELECT super_eventid FROM superevents")
    super_eventids = bcur.fetchall()
    for super_eventid in super_eventids:
        tcur.execute(
            "SELECT ET_name FROM triggered_searches WHERE blindsearch_coincidences = ?",
            (str(super_eventid[0]),),
        )
        triggered_searches = tcur.fetchall()
        if triggered_searches:
            a = [search[0] for search in triggered_searches]
            a = ", ".join(a)
            bcur.execute(
                "UPDATE superevents SET coincidences = ? WHERE super_eventid = ?",
                (a, str(super_eventid[0])),
            )
            bconn.commit()

    tconn.close()
    bconn.close()
