""" 
Author: Arhaan Ahmad
Injects a new trigger into the triggered queue
Usage:
python inject_queue.py [UTC time] [nature] [ra] [dec]
"""

import sqlite3
from astropy.time import Time
import argparse
from analysis_queued import insert_into_queue


def isot_to_astrosat(time: str)->float:
    """Utility function to convert UTC to astrosat time

        :param time: utc time as a string
        :type time: str
        return: Corresponding astrosat time
        :rtype: float
    """
    time0 = '2010-01-01T00:00:00'
    t0 = Time(time0,format='isot',scale='utc')
    t = Time(time,format='isot',scale='utc')
    dt = t - t0
    return dt.sec

def inject_queue(time: str, ra: float, dec: float, nature: str, graceid: str):
    """
    Inject a trigger into the queue
    :param time: time in UTC
    :param ra: The RA
    :param dec: The dec
    :param nature: Nature of the transient. Appears in the name of the geerate
    :param graceid: The eventid/graceid of the event
    """
    queuedb =sqlite3.connect('/home/czti/transient_search/queued_triggers') # Location of the queue db
    queuecur = queuedb.cursor()
    try: 
        insert_into_queue(time, "", ra, dec, nature, graceid, queuecur)
        queuedb.commit()
        queuedb.close()
        print("Succesfully inserted trigger")
    except sqlite3.IntegrityError:
         print("Already present in queue") # trigger time + mission is the primary key
    
if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument("time",type=str)
    parser.add_argument("nature", type=str) 
    parser.add_argument("ra",type=float, required=False) 
    parser.add_argument("dec", type=float, required=False)

    args=parser.parse_args()
    inject_queue(args.time, args.ra, args.dec, args.nature)