# Author: Arhaan Ahmad
# Handles the logic about scheduling queries notices and adding them to a db
# Needs to be continuosly run at all times in a separate screen.
# Command to run `python noticesScheduler.py`


import sqlite3
from queryNotices import queryAllNoticesWindow
from astrosat_time import astrosat_to_isot, isot_to_astrosat
from astropy.time import Time, TimeDelta
from apscheduler.schedulers.background import BackgroundScheduler
from time import sleep
from datetime import datetime
import os
import logging
from os.path import exists


logging.basicConfig(
    level=logging.DEBUG,
    filename="notices_proc.log",
    format="%(asctime)s - %(levelname)s - %(message)s",
    datefmt="%d-%b-%y %H:%M:%S",
)


def queryAndStoreNotices():
    """
    Does the task of looking for notices in the timespan: Previous run - 1 hour to Now. Adds these notices in our database, with triggered set to 0
    """
    if not exists("lastNoticeQueryTime.txt"):
        with open("lastNoticeQueryTime.txt", "w") as fl:
            print("lastNoticeQueryTime.txt did not exist before, creating")
            # Set a default first time. Setting it to be 20 Jan 2023 midnight
            fl.write("2023-01-20T00:00:00")

    with open("lastNoticeQueryTime.txt", "r") as fl:
        tstart = Time(fl.readline().strip(), format="isot") - TimeDelta(
            60 * 60, format="sec"
        )  # 1 hour before the last run
    tend = Time.now()  # Always run till present time
    print("Querying Notices")
    mdb = sqlite3.connect("motherload")
    queuedb = sqlite3.connect("/home/czti/transient_search/queued_triggers")
    cur = mdb.cursor()
    queuecur = queuedb.cursor()
    cur.execute(
        """ 
        CREATE TABLE IF NOT EXISTS notices (
        time real,
        mission text,
        ra float,
        dec float,
        url text,
        triggered BIT,
        isotime text,
        PRIMARY KEY(time, mission)
        );
    """
    )
    notices = queryAllNoticesWindow(tstart, tend)
    nNotices = 0
    for notice in notices:
        for j in notice[1]:
            nNotices += 1
            if notice[0][:-5] == "lvc_events":
                nature = "LVKN"
            else:
                nature = "GRBN"
            cur.execute(
                """
                INSERT OR IGNORE INTO notices (time, mission, ra, dec, url, triggered, nature)
            VALUES (?,?,?,?,?,?, ?)""",
                (isot_to_astrosat(j[0]), notice[0][:-5], j[1], j[2], j[4], 0, nature),
            )
            queuecur.execute(
                """
                INSERT OR IGNORE INTO triggers (trigger_time, mission, ra, dec, processed, nature, isotime)
                VALUES (?,?,?,?,?,?,?)""",
                (isot_to_astrosat(j[0]), notice[0][:-5], j[1], j[2], 0, nature, j[0]),
            )  # Write to the queue table as well, so that a triggered search is tun
            print(notice[0], j)

    print(f"Found {nNotices} notices")
    with open("lastNoticeQueryTime.txt", "w") as fl:
        fl.write(tend.isot)
    mdb.commit()
    mdb.close()
    queuedb.commit()
    queuedb.close()
    print("All DBs closed - waiting for the next run now \n")


if __name__ == "__main__":
    """
    Run queryAndStoreNotices every 30 minutes
    """
    scheduler = BackgroundScheduler()
    # scheduler.start()
    scheduler.add_job(
        queryAndStoreNotices,
        "interval",
        minutes=10,
        misfire_grace_time=None,
        next_run_time=datetime.now(),
    )  # TODO: Sit and fix a time

    print("Press Ctrl+{0} to exit".format("Break" if os.name == "nt" else "C"))

    try:
        scheduler.start()
        while True:
            sleep(1)
    except (KeyboardInterrupt, SystemExit):
        print("\nKeyboard Interrupted")
        scheduler.shutdown()
