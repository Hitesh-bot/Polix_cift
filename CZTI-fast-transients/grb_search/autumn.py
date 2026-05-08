import warnings
from queryNotices import queryAllNoticesWindow
from astrosat_time import astrosat_to_isot, isot_to_astrosat
import sqlite3

# import dateparser
# Ignore dateparser warnings regarding pytz
warnings.filterwarnings(
    "ignore",
    message="The localize method is no longer necessary, as this time zone supports the fold attribute",
)
import numpy as np
import pandas as pd

pd.options.mode.chained_assignment = None  # default='warn'
import glob, os
from datetime import datetime
import subprocess as subp
from astropy.time import Time, TimeDelta
import pexpect
import sys
from apscheduler.schedulers.background import BackgroundScheduler
from apscheduler.triggers.cron import CronTrigger

sys.path.insert(0, "/home/czti/CZTI-fast-transients/fluxlimit_codes/")
from slackbot_updates import message_cift
from time import sleep
import logging

logging.basicConfig(
    level=logging.DEBUG,
    filename="autumn_proc.log",
    format="%(asctime)s - %(levelname)s - %(message)s",
    datefmt="%d-%b-%y %H:%M:%S",
)

channel_id = "#cift_log"


def isot_to_astrosat(time):
    time0 = "2010-01-01T00:00:00"
    t0 = Time(time0, format="isot", scale="utc")
    t = Time(time, format="isot", scale="utc")
    dt = t - t0
    return dt.sec


def mkf(obsid, orbit):
    # return('''rsync -vzrutP -e 'ssh -o "ProxyCommand ssh -A czti@10.112.5.88 -W %h:%p"'
    # 'cztipoc@192.168.11.37:/data2/czti/level2/{obsid}/czti/orbit/{orbit}/*.mkf'
    # data/level2/{obsid}/czti/orbit/{orbit}'''.format(obsid = obsid, orbit = orbit))
    arunfolder = f"/data2/czti/level2/{obsid}/czti/orbit/{orbit}"
    homefolder = f"/home/czti/grb_search/data/level2/{obsid}/czti/orbit/{orbit}/."
    command = f"rsync -vzrutP cztipoc@192.168.11.37:{arunfolder}/*.mkf {homefolder}"
    return command


def m0(obsid, orbit):
    # return('''rsync -vzrutP -e 'ssh -o "ProxyCommand ssh -A czti@10.112.5.88 -W %h:%p"' cztipoc@192.168.11.37:/data2/czti/level2/{obsid}/czti/orbit/{orbit}/modeM0/*_bc.evt cztipoc@192.168.11.37:/data2/czti/level2/{obsid}/czti/orbit/{orbit}/modeM0/*livetime.fits /home/czti/grb_search/data/level2/{obsid}/czti/orbit/{orbit}/modeM0'''.format(obsid = obsid, orbit = orbit))
    arunfolder = f"/data2/czti/level2/{obsid}/czti/orbit/{orbit}/modeM0"
    homefolder = f"/home/czti/grb_search/data/level2/{obsid}/czti/orbit/{orbit}/modeM0"
    # command = f"rsync -vzrutP cztipoc@192.168.11.37:{arunfolder}/*_bc.evt cztipoc@192.168.11.37:{arunfolder}/*_bc_bunch.fits cztipoc@192.168.11.37:{arunfolder}/*livetime.fits {homefolder}/"
    command = f"rsync -vzrutP cztipoc@192.168.11.37:{arunfolder}/*_quad_clean.evt cztipoc@192.168.11.37:{arunfolder}/*_quad_badpix.fits cztipoc@192.168.11.37:{arunfolder}/*_quad_livetime.fits {homefolder}/"
    return command


def sync(command):
    # czti_token = os.environ['czti_vb_token']
    arun_token = os.environ["arun_token"]
    print(command)
    child = pexpect.spawn(command)
    # child.expect("czti@10.112.5.88's password:")
    # child.sendline(czti_token)
    # child.expect("cztipoc@192.168.11.37's password:")
    # child.sendline(arun_token)
    child.interact()
    # print('File Downloaded')


def triggerNotices(tmax: float):
    """
        Run triggered search for all notices till tmax
        Club closeby notices and run triggered search on these.

        Not used anywhere now, can delete in a while

    :param tmax: The max time for which we are supposed to have data
    :type tmax: float
    """
    mdb = sqlite3.connect("/home/czti/grb_search/motherload")
    cur = mdb.cursor()
    cur.execute(
        f"SELECT time, ra, dec, mission FROM notices WHERE triggered == 0 AND time < {tmax} ORDER BY time"
    )  # Run triggered search for all notices before the given time

    noticesSimpleList = cur.fetchall()

    for j in range(len(noticesSimpleList)):
        if (
            j == 0 or abs(noticesSimpleList[j][0] - noticesSimpleList[j - 1][0]) > 60
        ):  # Difference > 60 sec. Note that these times will be in astrosat time
            # Run triggered search for this notice
            time = astrosat_to_isot(noticesSimpleList[j][0])
            name = f"GRBN{time[2:-4]}"
            name = name.replace("-", "")
            name = name.replace(":", "")
            ra = noticesSimpleList[j][1]
            dec = noticesSimpleList[j][2]
            if dec is not None and ra is not None:
                print(
                    f"python /home/czti/CZTI-fast-transients/fluxlimit_codes/analysis_transient.py {name} {time} --ra {ra} --dec {dec} --nature GRB --limits no --rm yes"
                )
                subp.call(
                    f"python /home/czti/CZTI-fast-transients/fluxlimit_codes/analysis_transient.py {name} {time} --ra {ra} --dec {dec} --nature GRB --limits no --rm yes",
                    shell=True,
                )
            else:
                print(
                    f"python /home/czti/CZTI-fast-transients/fluxlimit_codes/analysis_transient.py {name} {time} --nature GRB --limits no --rm yes"
                )
                subp.call(
                    f"python /home/czti/CZTI-fast-transients/fluxlimit_codes/analysis_transient.py {name} {time} --nature GRB --limits no --rm yes",
                    shell=True,
                )

            # Set triggered to 1 in the notices db
            cur.execute(
                f"UPDATE notices SET triggered = 1 WHERE time == {noticesSimpleList[j][0]} AND mission == '{noticesSimpleList[j][3]}' "
            )
    mdb.commit()
    mdb.close()


def cift_process():
    url = "http://astrosat.iucaa.in/czti_dqr/orbitinfo.csv"

    df = pd.read_csv(url, nrows=500)

    df = df.drop(["observer", "obj"], axis=1)
    df["tstart"] = df["tstart"].apply(isot_to_astrosat)
    df["tend"] = df["tend"].apply(isot_to_astrosat)
    df = df[df["obsname"].str.split(pat="_", expand=True)[5].notnull()]
    # path = 'new_scripts/last_proc.txt'
    message_cift(
        "-------------------------------------------------------------------------------------------",
        channel=channel_id,
    )
    print("\nLatest Directory on DQR -      ", df["obsname"][0])
    message_cift(
        f"\nLatest Directory on DQR -      {df['obsname'][0]}", channel=channel_id
    )
    try:
        with open("/home/czti/grb_search/proc_obsids_new.txt", "r") as file:
            file.seek(0)
            data = file.readlines()
            data = list(set(data))
            data.sort()
            lines = []
            for line in data:
                lines.append(line)
            file.close()
    except:
        print("last_proc file not found / empty")
        logging.info("last_proc file not found / empty")

    with open("/home/czti/grb_search/proc_obsids_new.txt", "w") as file:
        file.seek(0)
        file.writelines(lines)
        file.close()

    n_lines = 500

    try:
        with open("/home/czti/grb_search/proc_obsids_new.txt", "r") as file:
            file.seek(0)
            data = file.readlines()[-n_lines:]
            # print(data.strip())
            print("Last CIFT Processed Directory -", data[-1].strip())
            message_cift(
                f"\nLast CIFT Processed Directory -     {data[-1].strip()}",
                channel=channel_id,
            )
            last_processed = []
            for line in data:
                last_processed.append(line.strip())
    except:
        print("last_proc file not found / empty")
        logging.info("last_proc file not found / empty")

    # Comparing with the main obsid+orbit number dump
    # proc_orbits = []
    # proc_obs = open('proc_obsids_new.txt','r').readlines
    # for i,obs in enumerate(proc_obs):
    #     proc_orbits.append(int(obs.split('level2_')[1][:5]))
    idx = df.index[df["obsname"].isin(last_processed)]

    n_l = idx[-1]
    df_new = df.truncate(after=n_l)

    # for id in last_processed:
    #     i = np.where(df['obsname']==id)[0]
    #     if len(i) == 0:
    #         idx = []
    #     else:
    #         idx.append(i[0])

    not_proc = []
    if len(idx) == 0:
        not_proc = []
    else:
        index_list = df_new.index.values.tolist()
        for i in index_list:
            if i in idx:
                continue
            else:
                not_proc.append(i)
    print("Not processed ids:", not_proc)
    message_cift(f"\nNot processed ids:    {not_proc}", channel=channel_id)
    if len(not_proc) == 0:
        logging.info("Nothing to process :)")
        print("\nNothing to process :)")
        message_cift("\nNothing to process :)", channel=channel_id)
        return 0
    else:
        diff = df.loc[not_proc]
        print(diff)
        split = diff["obsname"].str.split(pat="_", expand=True)
        diff["obsid"] = (
            split[0] + "_" + split[1] + "_" + split[2] + "_" + split[3] + "_" + split[4]
        )
        diff["orbit"] = split[5]
        diff = diff.drop("obsname", axis=1)

        grp = diff.groupby("obsid")
        obsids = list(grp.groups)
        print("Obsids: ", obsids, len(obsids))
        tracker = 0

        for i, obsid in enumerate(obsids):
            print("Processing - {}".format(obsids[i]))
            subp.call(
                f"mkdir -p /home/czti/grb_search/data/level2/{obsids[i]}/czti/orbit",
                shell=True,
            )
            print("Made folder for OBSID")
            orbits = grp.get_group(obsids[i])["orbit"].to_numpy()
            print("Orbits to be processed -", len(orbits))

            for j, orbit in enumerate(orbits):
                try:
                    print(orbits[j])
                    subp.call(
                        f"mkdir -p /home/czti/grb_search/data/level2/{obsids[i]}/czti/orbit/{orbits[j]}_V1.0/modeM0",
                        shell=True,
                    )
                except:
                    logging.error(
                        "Orbit %s directory exists, check if already processed",
                        orbits[j],
                    )
                    return "Folder exists, check if already processed."
                try:
                    # Checking if the data exists in NAS2
                    nasroot = "/mnt/nas2_czti/czti/level2"
                    base_path = f"{nasroot}/{obsid}/czti/orbit/{orbit}_V1.0"
                    filelist = glob.glob(f"{base_path}/modeM0/*_quad_clean.evt")
                    if len(filelist) > 0:
                        print("Found in NAS2, Rsyncing")
                        base_local = f"/home/czti/grb_search/data/level2/{obsid}/czti/orbit/{orbit}_V1.0"
                        subp.call(
                            f"rsync -vzrutP {base_path}/modeM0/*_quad_clean.evt {base_local}/modeM0/.",
                            shell=True,
                        )
                        subp.call(
                            f"rsync -vzrutP {base_path}/modeM0/*_quad_livetime.fits {base_local}/modeM0/.",
                            shell=True,
                        )
                        subp.call(
                            f"rsync -vzrutP {base_path}/modeM0/*_quad_badpix.fits {base_local}/modeM0/.",
                            shell=True,
                        )
                        subp.call(
                            f"rsync -vzrutP {base_path}/*.mkf {base_local}/.",
                            shell=True,
                        )
                        tracker += 1
                    else:
                        print("Downloading from ARUN")
                        sync(m0(obsid, str(orbit + "_V1.0")))
                        sync(mkf(obsid, str(orbit + "_V1.0")))
                        logging.info(
                            "Queue \n %(dirname)s %(orbitname)s",
                            {"dirname": obsids[i], "orbitname": orbits[j]},
                        )
                        tracker += 1
                except:
                    logging.error("Download failed for orbit %s", orbits[j])
                    message_cift(
                        f"\nDownload failed for orbit  {orbits[j]}", channel=channel_id
                    )
                    return "Download issue"
            try:
                with open("/home/czti/grb_search/lastProcessedDataTime.txt", "w") as f:
                    f.write(
                        str(max(grp.get_group(obsids[i])["tend"].to_numpy()))
                    )  # Write the time of the latest available data to a file. Used by triggered queue to find whether to run the asimov candidates again
            except Exception as e:
                logging.error("Writing lastProcessedDataTime failed")
                logging.error(e)
                return "Could not open lastProcessedDataTime"
            try:
                print("python /home/czti/CZTI-fast-transients/grb_search/run_them_all.py")
                return_val = subp.call("python /home/czti/CZTI-fast-transients/grb_search/run_them_all.py", shell=True)
                if return_val != 0: 
                    logging.error("Processing failed")
                    message_cift(f"\nProcessing failed for {orbits[j]}", channel=channel_id)
                else:
                    logging.info("Successfully processed")
                    message_cift(
                        f"\nSuccessfully processed {orbits[j]}", channel=channel_id
                    )
                    tracker += 1
            except:
                logging.error("Processing failed")
                message_cift(f"\nProcessing failed for {orbits[j]}", channel=channel_id)

                # return("Processing issue")
            # At this point check for all notices for this orbit

        # with open('new_scripts/last_proc.txt', 'a') as file:
        #     for i in range(diff.shape[0]):
        #         j = diff.shape[0]-i-1
        #         file.seek(0)
        #         file.write('\n')
        #         file.write(str(diff['obsid'][j]) + '_' + str(diff['orbit'][j]))
        #     file.close()
        last = min(not_proc)
        print(
            "Last processed orbit -",
            str(diff["obsid"][last]) + "_" + str(diff["orbit"][last]),
        )
        orb_num = str(diff["obsid"][last])
        orb_name = str(diff["orbit"][last])
        message_cift(
            f"\nLast processed orbit -  {orb_num}_{orb_name}", channel=channel_id
        )
        message_cift(
            f"\nAll orbits available processed - {diff['orbit'][not_proc]}",
            channel=channel_id,
        )
        print("All orbits available processed -", diff["orbit"][not_proc])


if __name__ == "__main__":
    scheduler = BackgroundScheduler()
    message_cift("\nAutumn is here", channel=channel_id)

    # scheduler.start()
    scheduler.add_job(
        cift_process,
        "interval",
        minutes=30,
        misfire_grace_time=None,
        next_run_time=datetime.now(),
    )

    # trigger = CronTrigger(year="2022", month="10", day="03", hour="2", minute="37", second="0")
    # scheduler.add_job(cift_process, trigger = trigger)

    print("Press Ctrl+{0} to exit".format("Break" if os.name == "nt" else "C"))

    try:
        scheduler.start()
        while True:
            sleep(1)
    except (KeyboardInterrupt, SystemExit):
        message_cift("\nAutumn is gone", channel=channel_id)
        print("\nKeyboard Interrupted")

        scheduler.shutdown()
