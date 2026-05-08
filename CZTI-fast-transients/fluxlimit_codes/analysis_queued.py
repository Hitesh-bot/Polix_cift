import os
import pandas as pd
import time
import math
import sqlite3
import wget
from astropy.table import Table, Column
from apscheduler.schedulers.background import BackgroundScheduler

# from astrosat_time import astrosat_to_isot
from datetime import datetime
import time
from bs4 import BeautifulSoup
import glob
import sys
import subprocess as subp
from watchdog.observers import Observer
from watchdog.events import FileSystemEventHandler, PatternMatchingEventHandler
from ligo.gracedb.rest import GraceDb

sys.path.insert(0, "/home/czti/grb_search")
sys.path.insert(0, "/home/czti/grb_search/new_scripts")
from analysis_transient import announce
from astrosat_time import isot_to_astrosat, astrosat_to_isot
from slackbot_updates import message_cift
from slack_sdk import WebClient

slack_token = os.environ["SLACK_TOKEN"]
sc = WebClient(token=slack_token)
client = GraceDb(service_url="https://gracedb.ligo.org/api")

channel_id = "#triggered_search_candidates"
# channel_id='testing'

def insert_into_queue(event_time, mission, ra, dec, nature, event_ID, queuecur):
    queuecur.execute(
                        """
                        INSERT OR IGNORE INTO triggers (trigger_time, mission, ra, dec, processed, nature, isotime, graceid)
                        VALUES (?,?,?,?,?,?,?,?)""",
                        (round(isot_to_astrosat(event_time),1), mission, ra, dec, 0, nature, event_time, event_ID)
    )
    

def new_slack_msg(time, nature, mission, outname, eventid):
    if eventid.startswith("S2"):  # Only new orbits are listed
        message_cift(f"LVK event {eventid}", channel=channel_id)
        message_cift("New trigger event: " + outname, channel=channel_id)
        message_cift("UTC time: " + time, channel=channel_id)
    elif nature != "LVKN":
        message_cift("New trigger event: " + outname, channel=channel_id)
        message_cift("Detected by: " + mission, channel=channel_id)
        message_cift("UTC time: " + time, channel=channel_id)
    else:
        pass


def triggered_searches():
    trigger_connection = sqlite3.connect("/home/czti/transient_search/queued_triggers")
    qts = trigger_connection.cursor()
    qts.execute(
        """CREATE TABLE IF NOT EXISTS triggers (
                    trigger_time real PRIMARY KEY,
                    processed bool,
                    mission text,
                    ra float,
                    dec float,
                    nature text,
                    isotime text,
                    graceid real UNIQUE
                    );"""
    )

    qts.execute("SELECT * FROM triggers WHERE processed != 1 ORDER BY trigger_time;")
    nonprocessed_list = qts.fetchall()
    print(f"nonprocessed_list: {nonprocessed_list}")

        # Process each trigger  
    for i in nonprocessed_list[:]:  # Iterate over a copy of the list to allow modification during iteration
        trig_time = i[0]
        nature = i[5]
        qts.execute(
            """
            SELECT rowid, * FROM triggers 
            WHERE (? - 30.0 <= trigger_time AND trigger_time <= ? + 30.0)
            AND nature = ?
            ORDER BY trigger_time;
            """,
            (trig_time, trig_time, nature)
        )
        trig_list = qts.fetchall()

        if len(trig_list) > 1:
            # Identify the earliest trigger
            earliest_trig = min(trig_list, key=lambda x: x[1])

            # Combine information from all triggers in the list
            combined_ra = earliest_trig[4]
            combined_dec = earliest_trig[5]
            combined_mission = earliest_trig[3]

            for trig in trig_list:
                if trig[3] == "swift":
                    combined_ra = trig[4]
                    combined_dec = trig[5]
                    combined_mission = trig[3]
                    break
                elif trig[4] is not None and trig[5] is not None:
                    combined_ra = trig[4]
                    combined_dec = trig[5]
                    combined_mission = trig[3]

            # Update the earliest trigger with the combined data
            qts.execute("""UPDATE triggers SET ra = ?, dec = ?, mission = ? WHERE rowid = ?;""", 
                        (combined_ra, combined_dec, combined_mission, earliest_trig[0]))
            print(f"Updated ra, dec, mission for rowid {earliest_trig[0]}")

            # Delete all other triggers with the same trigger_time, or within ±30 seconds, except the earliest
            qts.execute("""
                DELETE FROM triggers 
                WHERE (trigger_time = ? AND rowid != ?)
                OR (trigger_time >= ? - 30.0 AND trigger_time <= ? + 30.0 AND rowid != ?);
            """, (earliest_trig[1], earliest_trig[0], trig_time, trig_time, earliest_trig[0]))
            print(f"Deleted other triggers for trigger_time {earliest_trig[1]} except rowid {earliest_trig[0]}")

    # Commit the changes and close the connection
    trigger_connection.commit() 
    # SELECT ASIMOV that have a trigger time < tmax or select those on which asimov needs to be run
    qts.execute(
    "SELECT * FROM triggers WHERE processed != 1 ORDER BY trigger_time DESC LIMIT 10;"
    )# Selecting the last 60 unprocessed triggers

    for i in qts.fetchall():
        time = i[0]
        processed = i[1]
        mission = i[2]
        ra = i[3]
        dec = i[4]
        nature = i[5]
        eventid = i[6]
        time = astrosat_to_isot(time)
        time_obj = datetime.strptime(time, "%Y-%m-%dT%H:%M:%S.%f")
        formatted_time = time_obj.strftime("%y-%m-%dT%H:%M:%S") + f".{round(time_obj.microsecond / 100000):.1f}"
        outname = f"{nature}{formatted_time}"
        outname = outname.replace("-", "")
        outname = outname.replace(":", "")

        announce(f"{time}, {processed}, {ra}, {dec}, {nature}, {outname}, {eventid}")

        if nature == "LVKN":
            if eventid.startswith("S2"):       
                print(f"eventid: {eventid}")
                skymaps = glob.glob(f"/home/czti/GCN_products/skymaps/*{eventid}_*")
                print("skymap available:", skymaps)
                if len(skymaps) > 0:
                    skymap = skymaps[0]
                else:
                    print(f"Skymap not present for {outname}... Downloading it now")
                    try:
                        wget.download(
                            f"https://gracedb.ligo.org/api/superevents/{eventid}/files/bayestar.multiorder.fits,0",
                            "/home/czti/GCN_products/skymaps/",
                        )
                        skymapsd = glob.glob(
                            f"/home/czti/GCN_products/skymaps/{eventid}_*"
                        )
                    except:
                        wget.download(
                            f"https://gracedb.ligo.org/api/superevents/{eventid}/files/cwb.multiorder.fits,0",
                            "/home/czti/GCN_products/skymaps/",
                        )
                        skymapsd = glob.glob(
                            f"/home/czti/GCN_products/skymaps/*{eventid}_*"
                        )
                    if len(skymapsd) > 0:
                        skymap = skymapsd[0]
                        print(f"Skymap downloaded successfully for {outname}")
                    else:
                        skymap = 0
                        print(f"NO SKYMAP AVAILABLE for {outname}!")
            else:
                print(f"No Grace ID available for {outname}")
                skymap = 0
        else:
            pass

        def get_far(eventid):
             rsp = client.superevent(superevent_id=eventid).json()
             return rsp['far']

        if (dec is not None and ra is not None) and nature != "LVKN":
            command = f"python /home/czti/CZTI-fast-transients/fluxlimit_codes/analysis_transient.py {outname} {time} --ra {ra} --dec {dec}"
            print(command)
            subp.call(command, shell=True)
            
        elif nature == "LVKN":
            far = get_far(eventid)
            command = f"python /home/czti/CZTI-fast-transients/fluxlimit_codes/analysis_transient.py {eventid} {time} --bayestar_file {skymap} --nature GW"
            if far < 4e-07:
                command += " --limits yes"  
            print({command})
            
            subp.call({command}, shell=True)

        elif nature != "LVKN":
            command = f"python /home/czti/CZTI-fast-transients/fluxlimit_codes/analysis_transient.py {outname} {time}"
            
            print({command})
            subp.call({command}, shell=True)
        else:
            pass
        if nature == "LVKN":
            outname = eventid
        work_dir = "/home/czti/transient_search/" + outname 
        plot_dir = work_dir + "/Products/"

        # if event files are not downloaded, keep in queue
        if ((f"{work_dir}/asimov.png" in glob.glob(work_dir + "/*")) and not glob.glob(plot_dir)):
            print(os.listdir(work_dir))
            print("Orbit not available currently, asimov plot available.")
            message_cift("Asimov has run. Waiting for new orbits.", channel=channel_id)
            query = f"""
                                UPDATE triggers 
                                SET processed = 2 
                            WHERE trigger_time = {i[0]};
                                        """
            qts.execute(query)
    
            # Commiting the transaction to persist changes
            trigger_connection.commit()

        else:
            if outname + "_SAA_strikes_again.txt" in os.listdir(
                work_dir
            ):  # if satellite was in SAA, orbit is removed from queue
                print(f"Queue says Orbit in SAA for {outname}")
        
                query = f"""
                                UPDATE triggers 
                                SET processed = 1 
                            WHERE trigger_time = {i[0]};
                                        """
                qts.execute(query)
    
                # Commiting the transaction to persist changes
                trigger_connection.commit()
                new_slack_msg(time, nature, mission, outname, eventid)
                message_cift(f"Astrosat in SAA for {outname} :(", channel=channel_id)
                message_cift("-" * 25, channel=channel_id)

            elif outname + "_Angles_EO.txt" in os.listdir(
                plot_dir
            ):  # if source is EO, we remove it from queue
                print(f"Queue says source is EO for {outname}")
                
                query = f"""
                                UPDATE triggers 
                                SET processed = 1 
                            WHERE trigger_time = {i[0]};
                                        """
                qts.execute(query)
    
                # Commiting the transaction to persist changes
                trigger_connection.commit()
                new_slack_msg(time, nature, mission, outname, eventid)
                message_cift(f"Source is EO for {outname} :(", channel=channel_id)
                message_cift("-" * 25, channel=channel_id)

            else:  # if pdf files generated, remove from queue
                if glob.glob(plot_dir):
                    arr_txt = [x for x in os.listdir(plot_dir) if x.endswith(".png")]
                    if len(arr_txt) >= 1:
                        print(
                            f"Orbit processed properly and pdf files generated for {outname}"
                        )
                        new_slack_msg(time, nature, mission, outname, eventid)
                        message = f"Plots for {outname}:"
                        for file in arr_txt:
                            print(file)
                            upload = sc.files_upload(
                                file=plot_dir + file, filename=file
                            )
                            message = (
                                message + "<" + upload["file"]["permalink"] + "| >"
                            )
                        outP = sc.chat_postMessage(channel=channel_id, text=message)
                        message_cift("-" * 25, channel=channel_id)

                        for skymap in glob.glob(work_dir + "/Products/*_skymap_asat.pdf"):
                            upload = sc.files_upload(file=skymap, channels=channel_id)

                        if os.path.exists(
                            work_dir + "/Limits/rates"
                        ):  # Limits calculated for this
                            print(f"Limits calculated successfully for {outname} :)")
                            message_cift(
                                f"Limits calculated successfully for {outname} :)",
                                channel=channel_id,
                            )
                            for limits_file in glob.glob(
                                work_dir + "/Limits/Fluxlimits_integrated.txt"
                            ):
                                upload = sc.files_upload(
                                    file=limits_file, channels=channel_id
                                )
                            message_cift("-" * 25, channel=channel_id)
                
                        query = f"""
                                UPDATE triggers 
                                SET processed = 1 
                                WHERE trigger_time = {i[0]};
                                        """
                        qts.execute(query)
    
                        # Commit the transaction to persist changes
                        trigger_connection.commit()
                    else:
                        # Check if event_log.txt exists
                        log_file_path = f"{work_dir}/event_log.txt"
                        if os.path.exists(log_file_path):
                            with open(log_file_path, "r") as log_file:
                                log_content = log_file.read()

                            # Extract THETHA, PHI, and MISSION from log content
                            thetha = None
                            phi = None
                            mission = None
                            for line in log_content.splitlines():
                                if "THETHA" in line:
                                    thetha = line.split(":")[-1].strip()
                                if "PHI" in line:
                                    phi = line.split(":")[-1].strip()
                                if "MISSION" in line:
                                    mission = line.split(":")[-1].strip()

                            if thetha and phi and mission:
                                log_message = f"THETHA: {thetha}\nPHI: {phi}\nMISSION: {mission}"
                                message_cift(f"Event Log Details:\n{log_message}", channel=channel_id)

                                print(f"Event Log Details sent to Slack:\n{log_message}")
                            else:
                                print("Could not find THETHA, PHI, or MISSION in the log file.")


                    # else:
                    #     new_slack_msg(time, nature, mission, outname, eventid)
                    #     print(f"Pdfs not generated :( for {outname}")
                    #     query = f"""
                    #             UPDATE triggers 
                    #             SET processed = 2
                    #         WHERE trigger_time = {i[0]};
                    #                     """
                    #     qts.execute(query)
    
                    #     trigger_connection.commit()# Asimov not run properly on these
                    #     message_cift(
                    #         f"Pdfs not generated for {outname} :(", channel=channel_id
                    #     )
                    #     message_cift("-" * 25, channel=channel_id)
                else:
                    print(f"Products do not exist for {outname}")
                    query = f"""
                                UPDATE triggers 
                                SET processed = 2
                            WHERE trigger_time = {i[0]};
                                        """
                    qts.execute(query)
    
                    # Commit the transaction to persist changes
                    trigger_connection.commit()# Asimov not run properly on these

    trigger_connection.commit()

    qts.execute(
    "SELECT * FROM triggers WHERE trigger_time >= 458791133.8 AND processed != 1 ORDER BY trigger_time DESC;"
    )

    print("Not Processed yet:")
    # message_cift("Not Processed yet:", channel=channel_id)
    file1 = open("not_proc_queue.txt", "w")
    not_proc_queue = []
    for i in qts.fetchall():
        x = list(i)
        utc_time = astrosat_to_isot(x[0])
        i = tuple(x)
        i = (utc_time,) + i
        line = " ".join(str(x) for x in i)
        not_proc_queue.append(line + "\n")  
        print(i)
    file1.writelines(not_proc_queue)
    file1.close()
    # if file1:
    #     upload = sc.files_upload(file="not_proc_queue.txt", channels=channel_id)
    #     message_cift("-" * 50, channel=channel_id)

    trigger_connection.close()


class Watcher:
    def __init__(
        self,
        directory="/home/czti/GCN_products/payloads",
        handler=FileSystemEventHandler(),
    ):
        self.observer = Observer()
        self.handler = handler
        self.directory = directory

    def run(self):
        self.observer.schedule(self.handler, self.directory, recursive=True)
        self.observer.start()
        print("\nWatcher Running in {}/\n".format(self.directory))


class MyHandler(PatternMatchingEventHandler):
    # def __init__(self):
    #     # Set the patterns for PatternMatchingEventHandler
    #     PatternMatchingEventHandler.__init__(self, patterns=['*.xml'], ignore_directories=True, case_sensitive=False)

    def on_moved(self, event):
        trigger_connection = sqlite3.connect(
            "/home/czti/transient_search/queued_triggers"
        )
        qts = trigger_connection.cursor()
        qts.execute(
            """CREATE TABLE IF NOT EXISTS triggers (
                        trigger_time real PRIMARY KEY,
                        processed bool,
                        mission text,
                        ra float,
                        dec float,
                        isotime text,
                        nature text,
                        graceid real UNIQUE
                        );"""
        )
        # qts.execute("""PRAGMA table_info(triggers)""")
        # print((qts.fetchall()))
        xml_arr = []
        print("MOVED:", event.src_path, type(event))
        # xml_notice = os.path.basename(event.src_path)
        # message_cift(f"{event.src_path}", channel = channel_id)
        # payload_path = "/home/czti/GCN_products/payloads/"
        # xml_arr = [x for x in os.listdir(payload_path)]
        # # print("XML_ARR:", xml_arr)
        # print(len(xml_arr))
        # for xml_notice in xml_arr:          
        #     if "LVC" in xml_notice:
        #         filepath = os.path.join(payload_path, xml_notice)
        #         print(f"Reading {filepath}")
        #         file = open(payload_path + xml_notice, "r")
        #         content = file.read()
        #         xml_file = BeautifulSoup(content, "lxml")
        #         try:
        #             eventid = xml_file.find("param", {"name": "GraceID"})["value"]
        #         except:
        #             print("GraceID not found")
        #             continue
        #         print(f"Event ID: {eventid}")
        #         for i in xml_file.find_all("isotime"):
        #             isotime = i.text
        #         trig_time = isot_to_astrosat(isotime)
        #         qts.execute(
        #             "SELECT trigger_time FROM triggers WHERE trigger_time = ? AND mission = ?",
        #             (
        #                 trig_time,
        #                 "lvc_events",
        #             ),
        #         )
        #         data = qts.fetchall()
        #         if len(data) == 0:
        #             qts.execute(
        #                 """
        #             INSERT OR IGNORE INTO triggers (trigger_time, processed, nature, eventid)
        #             VALUES (?,?,?,?)""",
        #                 (trig_time, 0, "LVKN", eventid),
        #             ) #changed eventid to graceid
        #         else:
        #             qts.execute(
        #                 f"""
        #                         UPDATE triggers SET eventid = ? WHERE trigger_time = ?""",
        #                 (
        #                     eventid,
        #                     trig_time,
        #                 ),
        #             ) 
        #         subp.call(
        #             f"mv {payload_path+xml_notice} /home/czti/GCN_products/processed",
        #             shell=True,
        #         )
        #     else:
        #         pass

        # Triggers in a time window of +- 30sec are considered as a single trigger
        trigger_connection = sqlite3.connect("/home/czti/transient_search/queued_triggers")
        qts = trigger_connection.cursor()
        qts.execute(
            """CREATE TABLE IF NOT EXISTS triggers (
                        trigger_time real PRIMARY KEY,
                        processed bool,
                        mission text,
                        ra float,
                        dec float,
                        nature text,
                        isotime text,
                        graceid real UNIQUE
                        );"""
        )

        qts.execute("SELECT * FROM triggers WHERE processed != 1 ORDER BY trigger_time;")
        nonprocessed_list = qts.fetchall()
        print(f"nonprocessed_list: {nonprocessed_list}")

            # Process each trigger  
        for i in nonprocessed_list[:]:  # Iterate over a copy of the list to allow modification during iteration
            trig_time = i[0]
            nature = i[5]
            qts.execute(
                """
                SELECT rowid, * FROM triggers 
                WHERE (? - 30.0 <= trigger_time AND trigger_time <= ? + 30.0)
                AND nature = ?
                ORDER BY trigger_time;
                """,
                (trig_time, trig_time, nature)
            )
            trig_list = qts.fetchall()

            if len(trig_list) > 1:
                # Identify the earliest trigger
                earliest_trig = min(trig_list, key=lambda x: x[1])

                # Combine information from all triggers in the list
                combined_ra = earliest_trig[4]
                combined_dec = earliest_trig[5]
                combined_mission = earliest_trig[3]

                for trig in trig_list:
                    if trig[3] == "swift":
                        combined_ra = trig[4]
                        combined_dec = trig[5]
                        combined_mission = trig[3]
                        break
                    elif trig[4] is not None and trig[5] is not None:
                        combined_ra = trig[4]
                        combined_dec = trig[5]
                        combined_mission = trig[3]

                # Update the earliest trigger with the combined data
                qts.execute("""UPDATE triggers SET ra = ?, dec = ?, mission = ? WHERE rowid = ?;""", 
                            (combined_ra, combined_dec, combined_mission, earliest_trig[0]))
                print(f"Updated ra, dec, mission for rowid {earliest_trig[0]}")

                # Delete all other triggers with the same trigger_time, or within ±30 seconds, except the earliest
                qts.execute("""
                    DELETE FROM triggers 
                    WHERE (trigger_time = ? AND rowid != ?)
                    OR (trigger_time >= ? - 30.0 AND trigger_time <= ? + 30.0 AND rowid != ?);
                """, (earliest_trig[1], earliest_trig[0], trig_time, trig_time, earliest_trig[0]))
                print(f"Deleted other triggers for trigger_time {earliest_trig[1]} except rowid {earliest_trig[0]}")

        # Commit the changes and close the connection
        trigger_connection.commit() 
        trigger_connection.close()


        output = triggered_searches()

        # except:
        #     print("Some Error in xml reading")


class MyHandler_grb_notices(PatternMatchingEventHandler):
    def __init__(self):
        # Set the patterns for PatternMatchingEventHandler
        PatternMatchingEventHandler.__init__(
            self, patterns=["modeM0"], ignore_directories=False, case_sensitive=True
        )

    def on_created(self, event):
        print("Here too", event.src_path)
        print("/home/czti/grb_search/data/level2 New Data") 
        trigger_connection = sqlite3.connect("/home/czti/transient_search/queued_triggers")
        qts = trigger_connection.cursor()
        qts.execute(
            """CREATE TABLE IF NOT EXISTS triggers (
                        trigger_time real PRIMARY KEY,
                        processed bool,
                        mission text,
                        ra float,
                        dec float,
                        nature text,
                        isotime text,
                        graceid real UNIQUE
                        );"""
        )

        qts.execute("SELECT * FROM triggers WHERE processed != 1 ORDER BY trigger_time;")
        nonprocessed_list = qts.fetchall()
        print(f"nonprocessed_list: {nonprocessed_list}")

            # Process each trigger  
        for i in nonprocessed_list[:]:  # Iterate over a copy of the list to allow modification during iteration
            trig_time = i[0]
            nature = i[5]
            qts.execute(
                """
                SELECT rowid, * FROM triggers 
                WHERE (? - 30.0 <= trigger_time AND trigger_time <= ? + 30.0)
                AND nature = ?
                ORDER BY trigger_time;
                """,
                (trig_time, trig_time, nature)
            )
            trig_list = qts.fetchall()

            if len(trig_list) > 1:
                # Identify the earliest trigger
                earliest_trig = min(trig_list, key=lambda x: x[1])

                # Combine information from all triggers in the list
                combined_ra = earliest_trig[4]
                combined_dec = earliest_trig[5]
                combined_mission = earliest_trig[3]

                for trig in trig_list:
                    if trig[3] == "swift":
                        combined_ra = trig[4]
                        combined_dec = trig[5]
                        combined_mission = trig[3]
                        break
                    elif trig[4] is not None and trig[5] is not None:
                        combined_ra = trig[4]
                        combined_dec = trig[5]
                        combined_mission = trig[3]

                # Update the earliest trigger with the combined data
                qts.execute("""UPDATE triggers SET ra = ?, dec = ?, mission = ? WHERE rowid = ?;""", 
                            (combined_ra, combined_dec, combined_mission, earliest_trig[0]))
                print(f"Updated ra, dec, mission for rowid {earliest_trig[0]}")

                # Delete all other triggers with the same trigger_time, or within ±30 seconds, except the earliest
                qts.execute("""
                    DELETE FROM triggers 
                    WHERE (trigger_time = ? AND rowid != ?)
                    OR (trigger_time >= ? - 30.0 AND trigger_time <= ? + 30.0 AND rowid != ?);
                """, (earliest_trig[1], earliest_trig[0], trig_time, trig_time, earliest_trig[0]))
                print(f"Deleted other triggers for trigger_time {earliest_trig[1]} except rowid {earliest_trig[0]}")

        # Commit the changes and close the connection
        trigger_connection.commit() 
        trigger_connection.close()

        triggered_searches()


if __name__ == "__main__":
    # triggered_searches()

    # watchdog mode
    w = Watcher("/home/czti/GCN_products/payloads", MyHandler())
    v = Watcher("/home/czti/grb_search/data", MyHandler_grb_notices())
    u = Watcher("/home/czti/grb_search/kafka_xml_dir", MyHandler())
    w.run()
    v.run()
    u.run()

    message_cift("-" * 60, channel=channel_id)
    message_cift("Triggered searches are up and running!", channel=channel_id)
    message_cift("-" * 60, channel=channel_id)

    try:
        while True:
            time.sleep(1)
    except KeyboardInterrupt:
        message_cift("-" * 60, channel=channel_id)
        message_cift("Triggered searches are terminated", channel=channel_id)
        message_cift("-" * 60, channel=channel_id)

        w.stop()
        v.stop()
        print("\nWatcher Terminated\n")

    w.join()
    v.join()

    # # scheduler mode
    # scheduler = BackgroundScheduler()
    # scheduler.add_job(triggered_searches, 'interval', minutes=10, misfire_grace_time = None, next_run_time = datetime.now())
    # print('Press Ctrl+{0} to exit'.format('Break' if os.name == 'nt' else 'C'))
    # try:
    #     scheduler.start()
    #     while True:
    #         sleep(1)
    # except (KeyboardInterrupt, SystemExit):
    #     print('\nKeyboard Interrupted')
    #     scheduler.shutdown()
