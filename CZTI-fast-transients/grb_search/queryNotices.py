# Handles querying notices for a given time/window
# To run standalone, run `python queryNotices.py --ra {ra} --dec {dec} ISOTime`
# ra and dec are optional

import requests
import queue
from threading import Thread
from astropy.time import Time, TimeDelta
from bs4 import BeautifulSoup as bs
import argparse
import re
from astropy import units as u
from astropy.coordinates import SkyCoord, get_sun
import threading
from typing import List, Tuple

q = queue.Queue()
lock = threading.Lock()
finds = [] # Array to store the missions that found it
BASE_URL="https://gcn.gsfc.nasa.gov/"
links = [
        'konus_grbs.html', 
        'integral_grbs.html', 
        'integral_spiacs.html', 
        'swift_grbs.html', 
        #'bat_mon_alerts.html', 
        'agile_mcal.html', 
        'fermi_grbs.html', 
        'fermi_gbm_subthresh_archive.html', 
        'maxi_grbs.html', 
        'calet_triggers.html', 
        #'amon_icecube_gold_bronze_events.html', 
        #'amon_hawc_events.html', 
        #'amon_nu_em_coinc_events.html', 
        #'amon_icecube_cascade_events.html', 
        'gecam_events.html', 
        'lvc_events.html', 
        # 'swift_gnd_ana.html', 
        # 'snews_trans.html', #Might be useless for us
        # 'agile_grbs.html', 
        # 'counterpart_tbl.html', # Probably useless for us, this also requires small code change
        # 'fermi_lat_mon_trans.html', 
        # 'moa_events.html', 
        # 'sk_sn_events.html', 
        ]

def checkIfEvent(relLink: str, timeToCheck: Time, tolerance:float=5, ra:float=None, dec:float=None, maxAngularSep:float=1)->List[Tuple[Time, float, float, float, str]]:
    """Returns whether there is an event at the given time at the url BASE_URL/relLink

    :param relLink:
    :type relLink: str
    :param timeToCheck:
    :type timeToCheck: astropy.time.Time
    :param tolerance:tolerance in minutes
    :type tolerance: float
    :param dec: in degrees
    :type dec: float
    :param ra: in degrees
    :type ra: float
    :param maxAngularSep: in degrees
    :type maxAngularSep: float
    :rtype: List[Tuple[Time, float, float, float, str]]
    :returns: [(time, foundRA, foundDec, sepFromSun, url)]
    """
    findings = []
    if dec is not None and ra is not None:
        coordsToCheck = SkyCoord(ra=ra*u.degree, dec=dec*u.degree, frame='icrs')

    try:
        r = requests.get(f"{BASE_URL}{relLink}") 
    except ConnectionResetError:
        print(f"\033[91m Could not connect to {relLink}. Retrying in 30 seconds\033[0m")
        time.sleep(30)
        return checkIfEvent(relLink, timeToCheck, tolerance, ra, dec, maxAngularSep)
    # print(f"Starting search in {relLink}")
    p = bs(r.content, "html.parser") 
    table = p.findAll('table')[0]
    listOfRecords = table.findAll('tr')
    if re.match('.*(Trigger|Event|Observation|Transient).*', listOfRecords[0].find('th').text, re.IGNORECASE):
        listOfRecords = listOfRecords[1:]
        # If the first row is useless, ignore it
    if listOfRecords[0].find('th').text.strip() == "":
        listOfRecords = listOfRecords[1:]
        # If the first row is again useless, ignore it
        # Only happens for lvc_events

    #Find the column index containing date and time
    urlInd = 0
    dateInd = -1
    timeInd = -1
    raInd = -1
    decInd = -1
    foundRA = None
    foundDec = None
    sepFromSun = None
    url=""
    tableHeader = listOfRecords[0].findAll('th')
    for idx, x in enumerate(tableHeader):
        if re.match('.*Date.*', x.text, re.IGNORECASE):
            dateInd = idx
        if re.match('.*Time.*', x.text, re.IGNORECASE):
            timeInd = idx
        if re.match('.*RA.*', x.text, re.IGNORECASE):
            raInd = idx
        if re.match('.*Dec.*', x.text, re.IGNORECASE):
            decInd = idx
        if re.match('.*Trig.*', x.text, re.IGNORECASE):
            urlInd = idx
        if dateInd > 0 and timeInd > 0 and raInd>0 and decInd>0:
            break
    if dateInd < 0 or timeInd < 0:
        raise Exception("Could not find date or time column")
    if decInd < 0 and dec is not None:
        return []
    if raInd < 0 and ra is not None:
        return []
    # Return false if teh data does not have ra and dec data, but we need it
    listOfRecords = listOfRecords[1:]
    for i in listOfRecords:
        record = i.findAll('td')
        time = record[timeInd].text.strip()
        date = record[dateInd].text.strip()
        if raInd > 0 and decInd > 0:
            try:
                foundRA = float(record[raInd].text.strip())
                foundDec = float(record[decInd].text.strip())
                try:
                    url = record[urlInd].a["href"]
                except:
                    url = ""
            except Exception as e:
                print(e)
                # breakpoint()
        time = re.match("([^\.UT]*)", time).group(0) # Remove the milliseconds from the data if present. Also remove the trailing UT
        time = date+"T"+time
        try:
            time = Time.strptime(time, "%y/%m/%dT%H:%M:%S")
        except ValueError:
            try:
                time = Time.strptime(time, "%Y%m%dT%H:%M:%S")
            except ValueError:
                # This is for lvc
                try:
                    time = Time.strptime(time, "%Y/%m/%dT%H:%M:%S")
                except:
                    continue

        delta = time - timeToCheck
        if abs(delta) < TimeDelta(tolerance*60, format="sec"):
            if foundRA is not None and foundDec is not None:
                foundCoords = SkyCoord(ra=foundRA*u.degree, dec=foundDec*u.degree, frame='icrs')
                sepFromSun = foundCoords.separation(get_sun(time)).degree
                if dec is not None and ra is not None: 
                    if foundCoords.separation(coordsToCheck).degree > maxAngularSep:
                        continue

            # print(f"\033[92m Notice found in {relLink}\033[0m")
            findings.append((time, foundRA, foundDec, sepFromSun, url))
        if delta < TimeDelta(-tolerance*60, format='sec'):
            return findings
    return []

    #astropy time

# Run this if you want to renew the data on webpages of the various tables
# r = requests.get(f"{BASEURL}about.html")
# p = bs(r.content, "html.parser")
# allLinksTable = p.findAll('table')[4].findAll('tr')[2:] #First 2 entries are useless
# for row in allLinksTable:
#     if row.findAll('td')[1].find('a'): #See if there is a link in the second column, which is the one we want
#         links.append(row.findAll('td')[1].find('a')['href'])


def _worker(date:Time, ra: float, dec: float, tolerance: float):
    """Worker function that calls check if event. Used primarliy for concurrency, should never be needed to be called standalone
    """
    while True:
        item = q.get()
        try:
            noticesForThisMission = checkIfEvent(item, date, ra=ra, dec=dec, tolerance=tolerance)
            if len(noticesForThisMission) > 0:
                global finds
                with lock:
                    finds.append((item, [(i[0].value, i[1], i[2], i[3], i[4]) for i in noticesForThisMission]))
                pass
                # print(item)
        except Exception as e:
            q.task_done()
            print(f"For {item}")
            print(e)
            raise e
            # First mark the task done, else the queue would never be emptied
        q.task_done()



def queryAllNotices(date: Time, ra:float = None, dec: float = None, tolerance: float=5):
    """Query notices from all missions near a given time

    :param date: Isotime which to check for
    :type date: Time
    :param ra: The right ascension to look for, defaults to None
    :type ra: float, optional
    :param dec: The declination to look for, defaults to None
    :type dec: float, optional
    :param tolerance: The amount of tolerance allowed in the time in minutes, defaults to 5
    :type tolerance: float, optional
    :return: List like: [[missionName, (time, foundRA, foundDec, sepFromSun, url)]]
    """
    global finds
    finds = []
    for i in links:
        q.put(i)
    for _ in range(len(links)):
        Thread(target=_worker, daemon=True, args=(date,ra, dec,tolerance)).start()
    q.join()
    return finds 

def queryAllNoticesWindow(timeStart: Time, timeEnd: Time):
    """Query All notices in a given window

    :param timeStart: Start of the window
    :type timeStart: Time
    :param timeEnd: End of the window
    :type timeEnd: Time
    :return: List like: [[missionName, (time, foundRA, foundDec, sepFromSun, url)]]
    """
    return queryAllNotices(timeStart + (timeEnd-timeStart)/2, tolerance=((timeEnd-timeStart).to(u.min)/2).value)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Find Notices Within 5 minute range of a given datetime')
    parser.add_argument('datetime', type=str,
                    help='The time which is to be queried. In the same format as CIFT outputs')
    parser.add_argument('--ra', type=float, help='The RA around which to find')
    parser.add_argument('--dec', type=float, help='The dec around which to find')

    args = parser.parse_args()
    date = args.datetime
    try:
        date = re.match("([^\.]*)", date).group(0) # Remove the milliseconds from the data if present
        date = Time(date, format='isot', scale='utc')
    except:
        raise Exception("\033[91mPlease input date in correct format. It is the same as the format outputted by CIFT. For example 2022-12-09T05:49:43.000\033[0m")
    for i in queryAllNotices(date, args.ra, args.dec):
        print(f"Found in {i}")
    
