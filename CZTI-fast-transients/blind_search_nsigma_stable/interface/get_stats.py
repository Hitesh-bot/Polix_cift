# Handles the logic for generating the stats for scanning the superevents.
# Don't see any usecase where someone would be calling this file directly, it is called by blind interface to get the data to display on the home page

import sqlite3
from astropy.time import Time, TimeDelta
from astrosat_time import isot_to_astrosat
from .config import event_db_path
import os
# dbPath = '/home/sandesh/Desktop/flask/CZTI-fast-transients/sandesh/data_base'
# dbPath = '/Users/arhaan/Desktop/Projects/isurp/CZTI-fast-transients/grb_search/motherload'

base_dir = os.path.dirname(os.path.abspath(__file__))
dbPath = event_db_path



def getStats(startTime: Time, endTime: Time):
    """Generate stats for the superevents in a given window

    :param startTime: Start time of the window
    :type startTime: Time
    :param endTime: Endtime of the window
    :type endTime: Time
    :return: List, where each element is a tuple of the form (category, count)
    :rtype: List[Tuple]
    """
    startTime = isot_to_astrosat(startTime.isot)

    endTime = isot_to_astrosat(endTime.isot)
    mdb = sqlite3.connect(dbPath)
    curr = mdb.cursor()
    curr.execute(f"SELECT COUNT(*) FROM superevents WHERE triggertime <= {endTime} AND triggertime >= {startTime}")
    totalEvents = curr.fetchall()[0][0]
    curr.execute(f"SELECT status, COUNT(*) FROM superevents WHERE triggertime <= {endTime} AND triggertime >= {startTime} GROUP BY status")
    eventsGroupedByStatus = curr.fetchall()
    curr.execute("SELECT status from statuslist ORDER BY id")
    statusNames = list(list(zip(*curr.fetchall()))[0]) # index in this list would be id - 1
    for idx, i in enumerate(eventsGroupedByStatus):
        # print(i)
        if i[0] is None:
            eventsGroupedByStatus[idx] = ('Unchecked: Null', i[1])
        elif i[0] == '':
            eventsGroupedByStatus[idx] = ('Unchecked: Empty String', i[1])
        else:
            eventsGroupedByStatus[idx] = (statusNames[int(i[0])-1], i[1])
    
    eventsGroupedByStatus.append(('Total', totalEvents))
    return eventsGroupedByStatus

if __name__ == '__main__':
    print(getStats(Time(Time.now()-TimeDelta(60*60*24*15, format='sec'), format='isot'), Time.now())) # Print stats for the last 15 days
