import random
from datetime import datetime, timezone, timedelta, time
from gcn_kafka import Consumer
from confluent_kafka import TopicPartition
from astropy.coordinates import SkyCoord, get_sun
from astropy.time import Time, TimeDelta
from astropy import units as u
import sqlite3
from bs4 import BeautifulSoup
from astrosat_time import isot_to_astrosat
import numpy as np 
import pandas as pd
import xmltodict
import os
import argparse
from time import sleep
import json
from typing import Optional
# from analysis_queued import insert_into_queue

# Connect as a consumer.
# Warning: don't share the client secret with others.
config = {
    "group.id": "IIT GCN Bot",
    "auto.offset.reset": "earliest",
    "enable.auto.commit": False,
    "socket.timeout.ms": 300000,
    "broker.address.family": "v4",  # Force IPv4 to avoid IPv6 connectivity issues
    # "max.poll.interval.ms": 300000,
    # "session.timeout.ms": 300000,
}

# Subscribe to topics and receive alerts
topics = [        "gcn.classic.voevent.FERMI_GBM_ALERT",
                    "gcn.classic.voevent.LVC_PRELIMINARY",
                   "gcn.classic.voevent.LVC_INITIAL",
                  # "gcn.classic.voevent.FERMI_GBM_SUBTHRESH",
                  # "gcn.classic.voevent.SWIFT_BAT_SCALEDMAP",
                #   "gcn.classic.voevent.MAXI_TEST",
                  "gcn.classic.voevent.MAXI_UNKNOWN",
                #   "gcn.classic.voevent.SWIFT_XRT_POSITION",
                #   "gcn.classic.voevent.SWIFT_BAT_GRB_POS_TEST",
                #   "gcn.classic.voevent.FERMI_GBM_FIN_INTERNAL",
                  # "gcn.classic.voevent.SWIFT_XRT_CENTROID",
                  # "gcn.classic.voevent.SWIFT_XRT_IMAGE_PROC",
                  "gcn.classic.voevent.FERMI_GBM_FLT_POS",
                  # "gcn.classic.voevent.GRB_CNTRPART",
                  "gcn.classic.voevent.ICECUBE_ASTROTRACK_GOLD",
                  # "gcn.classic.voevent.FERMI_LAT_MONITOR",
                  # "gcn.classic.voevent.FERMI_LAT_OFFLINE",
                  "gcn.classic.voevent.LVC_RETRACTION",
                  # "gcn.classic.voevent.SWIFT_UVOT_POS_NACK",
                  "gcn.classic.voevent.SNEWS",
                   "gcn.classic.voevent.INTEGRAL_WEAK",
                  # "gcn.classic.voevent.FERMI_POINTDIR",
                   "gcn.classic.voevent.GECAM_GND",
                  # "gcn.classic.voevent.SWIFT_UVOT_FCHART_PROC",
                #   "gcn.classic.voevent.FERMI_GBM_ALERT_INTERNAL",
                  # "gcn.classic.voevent.AGILE_GRB_POS_TEST",
                  "gcn.classic.voevent.SWIFT_BAT_GRB_POS_ACK",
                  # "gcn.classic.voevent.INTEGRAL_POINTDIR",
                  # "gcn.classic.voevent.FERMI_GBM_POS_TEST",
                  # "gcn.classic.voevent.SWIFT_UVOT_DBURST_PROC",
                #   "gcn.classic.voevent.SWIFT_XRT_LC",
                  # "gcn.classic.voevent.SWIFT_XRT_IMAGE",
                  # "gcn.classic.voevent.SWIFT_UVOT_POS",
                  # "gcn.classic.voevent.SWIFT_UVOT_EMERGENCY",
                    # "gcn.classic.voevent.SWIFT_TOO_FOM",
                  "gcn.classic.voevent.FERMI_GBM_FIN_POS",
                  "gcn.classic.voevent.INTEGRAL_OFFLINE",
                  # "gcn.classic.voevent.SWIFT_XRT_SPECTRUM_PROC",
                #   "gcn.classic.voevent.FERMI_GBM_GND_INTERNAL",
                  "gcn.classic.voevent.INTEGRAL_WAKEUP",
                    # "gcn.classic.voevent.SWIFT_XRT_THRESHPIX_PROC",
                  "gcn.classic.voevent.IPN_RAW",
                  "gcn.classic.voevent.ICECUBE_ASTROTRACK_BRONZE",
                  "gcn.classic.voevent.LVC_EARLY_WARNING",
                  "gcn.classic.voevent.MAXI_KNOWN",
                  "gcn.classic.voevent.SWIFT_BAT_GRB_LC",
                #   "gcn.classic.voevent.AGILE_MCAL_ALERT",
                  "gcn.classic.voevent.ICECUBE_CASCADE",
                #    "gcn.classic.voevent.LVC_COUNTERPART",
                  # "gcn.classic.voevent.SWIFT_UVOT_FCHART",
                  # "gcn.classic.voevent.SWIFT_XRT_SPECTRUM",
                  "gcn.classic.voevent.LVC_UPDATE",
                #   "gcn.classic.voevent.FERMI_GBM_FLT_INTERNAL",
                  # "gcn.classic.voevent.COINCIDENCE",
                  "gcn.classic.voevent.SWIFT_BAT_QL_POS",
                  # "gcn.classic.voevent.SWIFT_XRT_THRESHPIX",
                  # "gcn.classic.voevent.SK_SN",
                  # "gcn.classic.voevent.FERMI_LAT_POS_TEST",
                  # "gcn.classic.voevent.SWIFT_POINTDIR",
                  # "gcn.classic.voevent.SWIFT_XRT_SPER_PROC",
                  "gcn.classic.voevent.FERMI_GBM_GND_POS",
                  "gcn.classic.voevent.INTEGRAL_REFINED",
                  # "gcn.classic.voevent.TEST_COORDS",
                  # "gcn.classic.voevent.SWIFT_TOO_SC_SLEW",
                  "gcn.classic.voevent.KONUS_LC",
                  # "gcn.classic.voevent.SWIFT_ACTUAL_POINTDIR",
                  "gcn.classic.voevent.HAWC_BURST_MONITOR",
                  "gcn.classic.voevent.GECAM_FLT",
                  # "gcn.classic.voevent.HETE_TEST",
                   "gcn.classic.voevent.INTEGRAL_SPIACS",
                  # "gcn.classic.voevent.SWIFT_UVOT_DBURST",
                  # "gcn.classic.voevent.SWIFT_SC_SLEW",
                  # "gcn.classic.voevent.SWIFT_FOM_OBS",
                  # "gcn.classic.voevent.UNKNOWN",
                  # "gcn.classic.voevent.SWIFT_XRT_SPER",
                  "gcn.classic.voevent.CALET_GBM_FLT_LC",
                  "gcn.notices.einstein_probe.wxt.alert",
                  "gcn.notices.svom.voevent.grm",
                  "gcn.notices.chime.frb",
                  "gcn.notices.dsa110.frb",
                  # "gcn.classic.voevent.SWIFT_BAT_TRANS",
                  # "gcn.classic.voevent.AMON_NU_EM_COINC",
]

def parse(a):
    p = BeautifulSoup(a, features = "xml")
    wherewhen = p.find('WhereWhen')
    what = p.find('What')

    ## SANITY CHECKS ##
    if wherewhen is None:
        # breakpoint()
        print('wherewhen not present in xml')
        return
    if what is None:
        print('what not present in xml')
        return
    
    ra = None
    dec = None
    try:
        ra = wherewhen.find('C1').text
        dec = wherewhen.find('C2').text
    except:
        ra = None
        dec = None
    
    error_radius = None
    try:
        error_radius = wherewhen.find('Error2Radius').text
        # SVOM sends -1.0000 for unknown error radius
        if error_radius and float(error_radius) < 0:
            error_radius = None
    except:
        error_radius = None

    event_time = wherewhen.find('ISOTime').text

    event_ID = None
    all_params = what.findAll('Param')

    run_ID = None
    for param in all_params:
        # print(param['name'])
        if param['name'] in ['GraceID', 'TrigID', 'Trigger_Number', 'event_id', 'Burst_Id']:
            event_ID = param['value']
        if param['name'] in ['run_id', 'Burst_SOD']:   # For Icecube and Konus
            run_ID = param['value']
        if param['name'] == 'src_error_90':
            error_radius = param['value']
            # print(error_radius)

    if event_ID and "MS" in event_ID:
        event_ID = None
           

    return ra, dec, error_radius, event_time, event_ID, run_ID

def _first_item(value):
    if isinstance(value, list):
        return value[0] if value else None
    return value


def _safe_float(value) -> Optional[float]:
    try:
        if value in (None, "", "None"):
            return None
        return float(value)
    except (TypeError, ValueError):
        return None


def parse_json_data(a: str, topic: str):
    data = json.loads(a)

    ra = _safe_float(data.get("ra"))
    dec = _safe_float(data.get("dec"))
    error_radius = _safe_float(data.get("ra_dec_error"))
    event_time = _first_item(data.get("trigger_time")) or data.get("trigger_time")

    raw_event_id = _first_item(data.get("id")) or data.get("event_id")
    run_ID = _first_item(data.get("run_id"))

    mission = (data.get("mission") or data.get("instrument") or "").strip().lower()
    topic_lower = topic.lower()
    if not mission:
        if "chime" in topic_lower:
            mission = "chime"
        elif "dsa110" in topic_lower:
            mission = "dsa110"
        elif "einstein" in topic_lower:
            mission = "einsteinprobe"
        else:
            mission = "unknown"
    elif mission == "wxt":
        mission = "einsteinprobe"

    nature = "FRBN" if mission in {"chime", "dsa110"} else "GRBN"

    return ra, dec, error_radius, event_time, raw_event_id, run_ID, mission, nature


xml_dir = '/home/sandy/Desktop/flask/CZTI-fast-transients/grb_search/kafka_xml_dir'
mdb = sqlite3.connect("/home/sandy/Desktop/flask/CZTI-fast-transients/grb_search/all_gcn_kafka_alerts.db")
# mdb = sqlite3.connect("/home/czti/user_area/rohan/grb_search/test_all_gcn_alerts")
queuedb = sqlite3.connect("/home/sandy/Desktop/flask/queued_triggers")
queuecur = queuedb.cursor()
cur = mdb.cursor()
cur.execute(
    """ 
    CREATE TABLE IF NOT EXISTS notices (
    time text,
    mission text,
    channel_name text,
    event_ID text,
    ra float,
    dec float,
    error_radius float,
    url text,
    triggered BIT,
    nature text,
    recvTime text,
    astrosat_time float,
    PRIMARY KEY(event_ID)
    );
"""
)

extra_page = {
    'lvc' : 'notices_l',
    'fermi' : 'other',
    'swift' : 'other',
    'integral' : 'other',
    'agile' : 'other',
    'gecam' : 'other',
    'snews' : 'other',
    'maxi' : 'other',
    'calet' : 'other',
    'ipn' : 'notices_k/auto',
    'konus' : 'notices_k',
    'icecube' : '',
    'svom' : 'other',
    'einsteinprobe' : 'other',
    'chime': 'other',
    'dsa110': 'other', 
}

def insert_into_queue(event_time, mission, ra, dec, nature, event_ID, queuecur):
    if ra == 0 or dec == 0:
        ra=None
        dec=None

    print(f'Inserting into queue: {event_time}, {mission}, {ra}, {dec}, {nature}, {event_ID}')    
    queuecur.execute(
                        """
                        INSERT OR IGNORE INTO triggers (trigger_time, mission, ra, dec, processed, nature, isotime, graceid)
                        VALUES (?,?,?,?,?,?,?,?)""",
                        (round(isot_to_astrosat(event_time),1), mission, ra, dec, 0, nature, event_time, event_ID)
    ) 

def searchTime(time_start: str, time_end: str, mission:str = None):
    """
    Searches for GCN alerts in start to end time
    Time should be in iso time format
    """
    print(f"Searching for GCN alerts {time_start} to {time_end}")
    time_start = Time(time_start, format='isot', scale = 'utc').value
    time_end = Time(time_end, format='isot', scale = 'utc').value
    if mission is None:
        cur.execute(
            """
            SELECT time, mission, ra, dec, error_radius, url, triggered, nature
            FROM notices
            WHERE time >=? AND time <=?
            ORDER BY time ASC
            """,
            (time_start, time_end)
        )

    else:
        cur.execute(
            """
            SELECT time, mission, ra, dec, error_radius, url, triggered, nature
            FROM notices
            WHERE time >=? AND time <=? AND mission=?
            ORDER BY time ASC
            """,
            (time_start, time_end, mission)
        )
        
    return pd.DataFrame(cur.fetchall(), columns = ['time', 'mission', 'ra', 'dec', 'error_radius', 'url', 'triggered', 'nature'])

def searchCoords(time_start: str, time_end: str, ra: float, dec: float,  angularSep: float=1, mission: str = None):
    """
    Searches for GCN alerts from start time to end time within an angular seperation from the given ra, dec
    Time should be in iso time format
    angular sep should be in degrees
    """
    if ra is None or dec is None:
        print("Searching using only time information")
        return searchTime(time_start, time_end, mission)
    try:
        time_start = Time(time_start, format='isot', scale = 'utc').value
        time_end = Time(time_end, format='isot', scale = 'utc').value
    except:
        print("Times should be in isot")
    
    missionQuery = ""
    if mission is not None:
        missionQuery = f"AND mission={mission}"

    print(f"Searching for GCN alerts {time_start} to {time_end}")
    
    print(f"Events within {angularSep} of ra={ra}, dec = {dec}")
    ra, dec, angularSep = float(ra), float(dec), float(angularSep)
    cur.execute(
        f"""
        SELECT time, mission, ra, dec, error_radius, url, triggered, nature
        FROM notices
        WHERE time >=? AND time <=? AND ra IS NOT NULL AND dec IS NOT NULL {missionQuery}
        ORDER BY time ASC
        """,
        (time_start, time_end)
    )

    records = pd.DataFrame(cur.fetchall(), columns = ['time', 'mission', 'ra', 'dec', 'error_radius', 'url', 'triggered', 'nature'])
    c2 = SkyCoord(records['ra'].values*u.degree, records['dec'].values*u.degree, frame='icrs')
    c1 = SkyCoord(ra=ra*u.degree, dec=dec*u.degree, frame='icrs')
    return records[c1.separation(c2).degree <= angularSep]

def process_events(consumer, message):

    channel_name = message.topic().split('.')[-1]
    value = message.value()
    nature_hint: Optional[str] = None
    
    if "notices" in message.topic():
        topic_lower = message.topic().lower()
        #Parse JSON or handle SVOM VOEvent
        if "svom" in topic_lower:
            # SVOM sends VOEvent XML via notices topic
            mission = 'svom'
            foundRA, foundDec, error_radius, event_time, alert_ID, run_ID = parse(value)
        else:
            # Einstein Probe and others send JSON
            parsed = parse_json_data(value, message.topic())
            (
                foundRA,
                foundDec,
                error_radius,
                event_time,
                alert_ID,
                run_ID,
                mission,
                nature_hint,
            ) = parsed
    else:
        # Parse XML
        mission = channel_name.split('_')[0].lower()
        foundRA, foundDec, error_radius, event_time, alert_ID, run_ID = parse(value)    

    if mission == "lvc":
        nature = "LVKN"
        if alert_ID is None:
            # Mock event
            print('Mock event')
            consumer.commit(message)
            return
        event_ID = alert_ID
    else:
        if alert_ID is None:
            return
        event_ID = alert_ID
        nature = nature_hint or "GRBN"
    print(mission, ' ', event_ID)

    try:
        if alert_ID is not None:
            repeating_ID = int(alert_ID)
            # print('repeating_ID', repeating_ID)
            if repeating_ID <= 0 or repeating_ID == 99999:
                print(f'repeating alert with event_ID {repeating_ID}')
                return
    except:
        repeating_ID = None

    if "notices" in message.topic():
        if "svom" in message.topic():
            # SVOM sends XML via notices topic
            save_to_file = xmltodict.parse(value)
        else:
            # Einstein Probe and others send JSON
            save_to_file = json.loads(value)
    else:
        save_to_file = xmltodict.parse(value)

    print(f"{mission=}")
    if "notices" in message.topic():
        # Handle notices topic URLs
        mission_key = (mission or "").lower()
        if mission_key == 'svom':
            # SVOM alerts portal (direct link pattern not yet confirmed)
            url = 'https://fsc.svom.org/alerts/'
        else:
            url = ''  # Other JSON notices don't yet expose stable URLs
    else:
        try:
            if mission == 'icecube':
                if channel_name == 'gcn.classic.voevent.ICECUBE_CASCADE':
                    url = 'https://gcn.gsfc.nasa.gov/notices_amon_icecube_cascade/' + run_ID + '_' + alert_ID +'.amon'
                else:
                    url = 'https://gcn.gsfc.nasa.gov/notices_amon_g_b/' + run_ID + '_' + alert_ID +'.amon'

            elif mission == 'konus' or mission == 'ipn':
                url = ''
                # extra_str = run_ID
                # if float(run_ID) < 1e4:
                #     extra_str = '0'*(4 - int(np.log(float(run_ID))/np.log(10.0))) + run_ID
                # url = 'https://gcn.gsfc.nasa.gov/' + extra_page[mission] + '/' + 'GRB' + event_time[:10].replace('-', '')  + '_' + extra_str + '_k.txt'
            else:
                url = 'https://gcn.gsfc.nasa.gov/' + extra_page[mission] + '/' + alert_ID +'.' + mission
        except:
            # breakpoint()
            print('Error Generating the url')
            return
    print(foundRA, foundDec, event_time, mission, url, nature, event_ID)

    if foundRA == None and foundDec == None:
        print('RA and Dec Not present')
    else:
        foundRA, foundDec = float(foundRA), float(foundDec)
        # foundCoords = SkyCoord(ra=foundRA*u.degree, dec=foundDec*u.degree, frame='icrs')
#         sepFromSun = foundCoords.separation(get_sun(Time(event_time, format='isot', scale='utc')
# )).degree

    # with open('Kafka_Logs', 'a') as f:
    #     f.write('Found the event for ' + mission + ' triggered at ' + event_time + '\n')
    # with open('xml_logs', 'ab') as f:
    #     f.write(value)
    
    dir_name = f"{xml_dir}/{mission.split('_')[0]}/{event_time[:4]}/{event_time[:7]}/{event_ID}"
    os.makedirs(dir_name, exist_ok=True)
    if "notices" in message.topic():
        if "svom" in message.topic():
            # SVOM sends XML via notices topic
            with open(f"{dir_name}/{alert_ID}_{channel_name}.xml", "w") as f:
                f.write(xmltodict.unparse(save_to_file, pretty=True))
        else:
            # Einstein Probe and others send JSON
            with open(f"{dir_name}/{alert_ID}_{channel_name}.json", "w") as f:
                json.dump(save_to_file, f, indent=4)
    else:
        with open(f"{dir_name}/{alert_ID}_{channel_name}.xml", "w") as f:
            f.write(xmltodict.unparse(save_to_file, pretty=True))

    try:
        astrosat_time =  round(isot_to_astrosat(event_time), 1)
    except:
        astrosat_time = None
    print('Found the event: ' + mission)

    cur.execute(
            """
            INSERT OR REPLACE INTO notices (time, mission, event_ID, channel_name, ra, dec, error_radius, url, triggered, nature, recvTime, astrosat_time)
        VALUES (?,?,?,?,?,?,?,?,?,?,?, ?)""",
            (event_time, mission, event_ID, channel_name, foundRA, foundDec, error_radius, url, 0, nature, datetime.now().isoformat(), astrosat_time),
        )
    print('Queue inserted successfully')
    nerrors = 0
    while True:
        try:
            print(f'Inserting into the queue for event_ID={event_ID} and mission={mission}')
            insert_into_queue(event_time, mission, foundRA, foundDec, nature, event_ID, queuecur)
            nerrors = -1
            break
        except:
            print('Error in inserting into the queue')
            nerrors += 1
            if nerrors > 10:
                print("Queue is busy for too long")
                break
            sleep(30) # Sleep for 30 seconds
            continue
    if nerrors == -1:
        mdb.commit()
        queuedb.commit()
        # with open('Kafka_Logs', 'a') as f:
        #     f.write('Written to the Database')
        consumer.commit(message)
        print('Commiting Done')

def start_bot():
    consumer = Consumer(client_id='g4iik5dl8v37f498qlu2g63ve',
                    client_secret='13i09ajn883g2ikf545a23rpiqvc6d1v9smfupu0cf93ua3krr4o',
                    domain="gcn.nasa.gov",
                    config=config,
                    )
    consumer.subscribe(topics)
    print(f"You can rest now, my watch has started")
    numiters = 0
    while True:
        numiters += 1
        # print(numiters)
        if numiters % 1000 == 0:
                print(f"============= Alive at {datetime.now().hour}:{datetime.now().minute} =============")
                numiters = 0
        

        for message in consumer.consume(timeout=0.3):
            # Print the topic and message ID
            if message.error():
                print(message.error())
                continue
            print(f'topic={message.topic()}, offset={message.offset()}')
            process_events(consumer, message)

      
def extract_logged_events(time_start, time_end):
##### extracts events for a day from the given start time #######
# time_start and time_end must be given in utc

    time_start = datetime.fromisoformat(time_start)
    time_end = datetime.fromisoformat(time_end)
    # time_end = Time(time_start, format='isot', scale = 'utc').value
    start_timestamp = int(time_start.timestamp() * 1000)
    end_timestamp = int(time_end.timestamp() * 1000)

    print(f"You can rest now, my watch has started")
    delta_timestamp = 30*86400000 # +1 day
    
    for topic in topics:
        for timestamp1 in range(start_timestamp, end_timestamp, delta_timestamp):
            timestamp2 = min(timestamp1 + delta_timestamp, end_timestamp)
            print(timestamp1, timestamp2, timestamp2 - timestamp1)
            # topics = ["gcn.classic.voevent.ICECUBE_ASTROTRACK_BRONZE", "gcn.classic.voevent.ICECUBE_ASTROTRACK_GOLD",  "gcn.classic.voevent.ICECUBE_CASCADE"]
            # topics = ["gcn.classic.voevent.IPN_RAW", "gcn.classic.voevent.KONUS_LC"]
        
            consumer = Consumer(client_id='g4iik5dl8v37f498qlu2g63ve',
                    client_secret='13i09ajn883g2ikf545a23rpiqvc6d1v9smfupu0cf93ua3krr4o',
                    domain="gcn.nasa.gov",
                    config=config,
                    )
            start = consumer.offsets_for_times(
            [TopicPartition(topic, 0, timestamp1)])
            end = consumer.offsets_for_times(
                [TopicPartition(topic, 0, timestamp2)])

            consumer.assign(start)
            if (end[0].offset - start[0].offset) >= 0:
                print(f'{topic}: ', len(consumer.consume(end[0].offset - start[0].offset, timeout=1)))
                for message in consumer.consume(end[0].offset - start[0].offset, timeout=1):
                    if message.error():
                        print(message.error())
                        continue
                    # print(message.value())
                    process_events(consumer, message)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(
                    prog='kafkaNotices',
                    description='Bot to query all gcn notices, and search in our database for notices we have found',
                )
    parser.add_argument( '-l', '--logged',  action='store_true', help='Query for previous notices in a timerange')
    parser.add_argument('-s', '--search',
                    action='store_true', help='Search for notices in the database')
    parser.add_argument('--tstart', help="time start in isot")
    parser.add_argument('--tend', help="time end in isot")
    parser.add_argument('--ra', help="right ascension in degrees")
    parser.add_argument('--dec', help="declination in degrees")
    parser.add_argument('--sep', help="angular separation in degrees")
    parser.add_argument('--mission', help="mission name")
    parser.add_argument('--filename', help='filename to save the results to')

    args = parser.parse_args()

    if not args.search:
        if not args.logged:
            start_bot()
            exit()
        else:
            if args.tstart is None or args.tend is None:
                parser.error("Time start and time end must be provided for search")
            extract_logged_events(args.tstart, args.tend)

    if args.search:
        if args.tstart is None or args.tend is None:
            parser.error("Time start and time end must be provided for search")
        if bool(args.ra) ^ bool(args.dec):
            parser.error('--ra and --dec must be given together')

        results = searchCoords(args.tstart, args.tend, args.ra, args.dec, args.sep, args.mission)
        print(results)
        # if args.filename is not None:
        #     with open(args.filename, 'w') as f:
        #         for i in results:
        #             f.write(str(i) + '\n')
        # else:
        #     print(results)
