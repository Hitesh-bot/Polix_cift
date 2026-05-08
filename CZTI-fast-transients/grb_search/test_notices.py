from astropy.time import Time
from queryNotices import queryAllNoticesWindow
from astrosat_time import isot_to_astrosat
import sqlite3
import argparse
import datetime
from datetime import timedelta
parser = argparse.ArgumentParser(description='Find Notices Within 5 minute range of a given datetime')
now = datetime.datetime.now()
onedayago = now - timedelta(days=1)
parser.add_argument('--startTime', type=str, default=onedayago.strftime("%Y-%m-%dT%H:%M:%S"),
                    help='The start time')
parser.add_argument('--endTime', type=str, help='The endtime', default=now.strftime("%Y-%m-%dT%H:%M:%S"))
args = parser.parse_args()
startTime = args.startTime
endTime = args.endTime

actualNotices = queryAllNoticesWindow(Time(startTime), Time(endTime))

mdb = sqlite3.connect("/home/czti/grb_search/all_gcn_alerts")
cur = mdb.cursor()
# print(f"SELECT * FROM notices WHERE time < {isot_to_astrosat(endTime)} AND time > {isot_to_astrosat(startTime)}")
cur.execute(f"SELECT * FROM notices WHERE astrosat_time < {isot_to_astrosat(endTime)} AND astrosat_time > {isot_to_astrosat(startTime)}")

foundNotices = cur.fetchall()
lenActual = 0
for i in actualNotices:
    lenActual += len(i[1])
print(f"We detected {len(foundNotices)} notices out of {lenActual}")

# print(f"Found: {foundNotices}")
# print(f"Actual: {actualNotices}")
