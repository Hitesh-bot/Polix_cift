import yaml
from astropy.time import Time, TimeDelta
import numpy as np
import time
from astropy.table import Table
from Orbit import Orbit
from astropy.io import fits
from ligo.skymap.io import read_sky_map  # type: ignore
from SuperEvent import SuperEvent
import subprocess as subp
from gwproducts import generate_skymap_and_angles
import sqlite3
import os
from Algorithms import Cumsum
import logging
from typing import TYPE_CHECKING
from slack_bot import cift_message, upload_images_to_slack

if TYPE_CHECKING:
    from logging import Logger

main_config = os.path.dirname(__file__) + "/config.yaml"
config_path_triggered = os.path.dirname(__file__) + "/triggered.yaml"


def _load_triggered_config() -> dict:
    print(f"Loading triggered search config from {config_path_triggered}")
    try:
        with open(config_path_triggered, "r") as f:
            config = yaml.safe_load(f) or {}
    except FileNotFoundError:
        config = {}
    except yaml.YAMLError as exc:
        print(f"Error parsing {config_path_triggered}: {exc}")
        config = {}
    print(f"Loaded triggered search config: {config}")
    config.setdefault("ra", None)
    config.setdefault("dec", None)
    nature = (config.get("nature") or "GRB").strip().upper()
    config["nature"] = nature if nature else "GRB"
    limits = (config.get("limits") or "no").strip().lower()
    config["limits"] = limits if limits else "no"
    config.setdefault("skymap", "")
    print(f"the final triggered search config after setting defaults: {config}")
    return config


class TriggeredSearch:
    def __init__(
        self,
        obsnames: list[tuple[str, int]],
        triggertime: str,
    ):

        self.triggertime = Time(triggertime, format="isot")

        with open(main_config, "r") as f:
            self.config: dict = yaml.safe_load(f)

        self.config_triggered: dict = _load_triggered_config()

        self.triggered_data_dir: str = self.config["triggered_data_dir"]
        self.kafka_db: str = self.config["kafka_db"]
        self.blindsearch_db: str = self.config["db"]
        self.triggeredsearch_db: str = self.config["triggered_db"]
        self.code_dir: str = self.config["code_directory"]

        if obsnames is not None:
            for obsid, orbit in obsnames:
                try:
                    self.orbit = Orbit(obsid=obsid, orbit=orbit, config=self.config)
                except AssertionError as e:
                    print(e)
                    cift_message(e)

    def astrosat_to_isot(self, czti_time) -> str:
        time0 = "2010-01-01T00:00:00"
        t0 = Time(time0, format="isot", scale="utc")
        time = float(czti_time)
        dt = TimeDelta(time, format="sec")
        t = t0 + dt

        # Round the fractional seconds to one decimal place
        isot_str = t.isot.split(".")
        if len(isot_str) > 1:
            rounded_fraction = round(float("0." + isot_str[1]), 1)
            self.triggertime_utc = f"{isot_str[0]}.{str(rounded_fraction)[2:]}"
        else:
            self.triggertime_utc = isot_str[0]

        return self.triggertime_utc

    def make_sql_table(self) -> None:

        self.triggered_db = sqlite3.connect(self.triggeredsearch_db)
        cursor = self.triggered_db.cursor()

        # Create table if not exists
        cursor.execute(
            """
            CREATE TABLE IF NOT EXISTS triggered_searches (
                ET_name TEXT,
                triggertime_isot REAL,
                triggertime REAL,
                orbit REAL,
                obsid TEXT,
                missionname TEXT,
                linktonotice TEXT,
                nature TEXT,
                status TEXT,
                blindsearch_coincidences TEXT,
                RA REAL,
                DEC REAL,
                theta REAL,
                phi REAL,
                czt_t90 REAL,
                veto_t90 REAL,
                czt_t05 REAL,
                czt_t95 REAL,
                czt_pre REAL,
                czt_post REAL,
                czt_total_counts INTEGER,
                czt_peak_rate REAL,
                czt_background_rate REAL,
                czt_t90_rejection_fraction REAL,
                czt_quadrants TEXT,
                classification TEXT,
                veto_t05 REAL,
                veto_t95 REAL,
                veto_pre REAL,
                veto_post REAL,
                veto_total_counts INTEGER,
                veto_peak_rate REAL,
                veto_background_rate REAL,
                veto_t90_rejection_fraction REAL,
                veto_quadrants TEXT,
                PRIMARY KEY (ET_name)  
            );
            """
        )
        self.triggered_db.commit()

    def process(self):
        """
        Processes the triggered search event by executing the required steps.
        """
        print(f"Processing triggered search for {self.triggertime.isot}")
        cift_message(f"Processing triggered search for {self.triggertime.isot}")
        orbit = self.orbit.orbit
        obsid = self.orbit.obsid
        mjd_t0 = Time(55197.00, format="mjd")
        czti_time = (self.triggertime - mjd_t0).sec
        eventid = f"S{czti_time}"
        self.triggertime_utc = self.astrosat_to_isot(czti_time)
        t = Time(self.triggertime_utc, format="isot")
        formatted_time = t.strftime("%Y%m%dT%H%M%S")
        year = str(self.triggertime_utc).split("-")[0]
        ET_name = f"ET{formatted_time}"
        print(f"Generated ET name: {ET_name}")
        cift_message(f"Generated ET name: {ET_name}")
        os.makedirs(
            f"{self.triggered_data_dir}/{year}/ET{formatted_time}/products",
            exist_ok=True,
        )
        self.make_sql_table()

        # Inserting notice coincidences into the database
        mdb = sqlite3.connect(self.kafka_db)
        cur = mdb.cursor()
        cur.execute(
            """
                SELECT mission, url 
                FROM notices 
                WHERE (? - 50.0 < astrosat_time) AND (astrosat_time < ? + 50.0) 
                ORDER BY astrosat_time;
                """,
            (czti_time, czti_time),
        )

        notice_list = cur.fetchall()
        mdb.commit()
        cur.close()
        print(f"Notice list: {notice_list}")

        mdb.close()

        if notice_list:
            mission_names = []
            urls = []
            for mission, url in notice_list:
                mission_names.append(mission)
                urls.append(url)
            mission_names_str = ", ".join(mission_names)
            urls_str = ", ".join(urls)

            cursor = self.triggered_db.cursor()
            cursor.execute(
                """
                INSERT INTO triggered_searches (ET_name, missionname, linktonotice, orbit, obsid)
                VALUES (?, ?, ?, ?, ?)
                ON CONFLICT(ET_name) DO UPDATE SET
                    missionname = excluded.missionname,
                    linktonotice = excluded.linktonotice
                """,
                (ET_name, mission_names_str, urls_str, orbit, obsid),
            )
            notice_str = ""
            for i, j in zip(mission_names, urls):
                notice_str += f"{i}: {j}\n"

            cift_message(
                f"Notice(s) found for {ET_name}: {notice_str}",
                self.config["triggered_candidate"],
            )
            self.triggered_db.commit()
            cursor.close()
        else:
            print("No notices found in the database for this event.")
            cift_message(
                f"No notices found in the database for {ET_name}.",
                self.config["triggered_candidate"],
            )
            cursor = self.triggered_db.cursor()
            cursor.execute(
                """
                INSERT INTO triggered_searches (ET_name, missionname, linktonotice, orbit, obsid)
                VALUES (?, ?, ?, ?, ?)
                ON CONFLICT(ET_name) DO UPDATE SET
                    missionname = excluded.missionname,
                    linktonotice = excluded.linktonotice
                """,
                (ET_name, "None", "None", orbit, obsid),
            )
            self.triggered_db.commit()
            cursor.close()
        try:
            db = sqlite3.connect(self.blindsearch_db)
            bcursor = db.cursor()
            bcursor.execute(
                """
                SELECT super_eventid 
                FROM superevents
                WHERE (? - 50.0 < triggertime) AND (triggertime < ? + 50.0)
                """,
                (czti_time, czti_time),
            )
            sevent_id = bcursor.fetchall()
            db.commit()
            bcursor.close()
            db.close()

            if sevent_id:
                cursor = self.triggered_db.cursor()
                cursor.execute(
                    """
                    UPDATE triggered_searches 
                    SET blindsearch_coincidences = ?
                    WHERE ET_name = ?
                    """,
                    (str(sevent_id[0][0]), ET_name),
                )
                self.triggered_db.commit()
                cursor.close()
        except:
            sevent_id = None

        logger = logging.getLogger("CZTI")
        logger.setLevel(logging.INFO)
        if not logger.handlers:
            ch = logging.StreamHandler()
            formatter = logging.Formatter("%(asctime)s - %(levelname)s - %(message)s")
            ch.setFormatter(formatter)
            logger.addHandler(ch)

        self.split = self.orbit.find_split(czti_time)

        if self.split == -1:
            print(
                f"Skipping processing for {czti_time} as it falls within an SAA window."
            )
            cift_message(
                f"Skipping processing for {czti_time} as it falls within an SAA window."
            )
            cift_message(
                f"Event {ET_name} falls within SAA window.",
                self.config["triggered_candidate"],
            )
            cursor = self.triggered_db.cursor()
            cursor.execute(
                """
                UPDATE triggered_searches SET triggertime_isot = ?, triggertime = ?, nature = ?, status = ?, classification = 'unclassified'
                WHERE ET_name = ?
                """,
                (
                    str(self.triggertime.isot),
                    czti_time,
                    self.config_triggered["nature"],
                    "SAA",
                    ET_name,
                ),
            )
            self.triggered_db.commit()
            cursor.close()
            return

        superevent = SuperEvent(
            orbit_ob=self.orbit,
            eventid=eventid,
            triggertime=czti_time,  # type: ignore
            num_events=1,
            orbit=self.orbit.orbit,
            orbit_path=self.orbit.data_dir,
            logger=logger,
            triggertime_isot=self.triggertime_utc,
            coinc=sevent_id[0][0] if sevent_id else None,
        )

        # Check if in SAA
        with fits.open(self.orbit.mkf) as hdul:  # type: ignore
            saa_starts, saa_ends = self.orbit.find_saa(hdul)

        for start, end in zip(saa_starts, saa_ends):
            if int(start) <= czti_time <= int(end):  # type: ignore
                print(
                    f"Skipping processing for {czti_time} as it falls within an SAA window."
                )
                cift_message(
                    f"Skipping processing for {czti_time} as it falls within an SAA window."
                )
                cift_message(
                    f"Event {ET_name} falls within SAA window.",
                    self.config["triggered_candidate"],
                )
                cursor = self.triggered_db.cursor()
                cursor.execute(
                    """
                    UPDATE triggered_searches (ET_name, triggertime_isot, triggertime, nature, status)
                    VALUES (?, ?, ?, ?, ?)
                    """,
                    (
                        ET_name,
                        str(self.triggertime.isot),
                        czti_time,
                        self.config_triggered["nature"],
                        "SAA",
                    ),
                )
                self.triggered_db.commit()
                cursor.close()
                return

        self.orbit.bin_and_store_data()
        self.orbit.detrend_lcs()

        cursor = self.triggered_db.cursor()
        cursor.execute(
            """
            UPDATE triggered_searches
            SET triggertime_isot = ?, triggertime = ?, nature = ?, status = ?
            WHERE ET_name = ?
            """,
            (
                str(self.triggertime.isot),
                czti_time,
                self.config_triggered["nature"],
                "unprocessed",
                ET_name,
            ),
        )
        self.triggered_db.commit()
        cursor.close()
        ra = self.config_triggered["ra"]
        dec = self.config_triggered["dec"]
        if ra not in [None, "None"] and dec not in [None, "None"]:
            ra = float(ra)
            dec = float(dec)
            print(
                f"python {self.code_dir}All_angles.py {self.orbit.mkf} {ra} {dec} {self.triggertime.isot} --out {self.triggered_data_dir}/{year}/ET{formatted_time}/products/{eventid}"
            )
            subp.call(
                f"python {self.code_dir}All_angles.py {self.orbit.mkf} {ra} {dec} {self.triggertime.isot} --out {self.triggered_data_dir}/{year}/ET{formatted_time}/products/{eventid}",
                shell=True,
            )
            tab_ang = Table.read(
                f"{self.triggered_data_dir}/{year}/ET{formatted_time}/products/{eventid}_Angles.txt",
                format="ascii",
            )
            ang = {
                tab_ang["Parameter"][el]: tab_ang["Value"][el]
                for el in range(len(tab_ang))
            }
            theta = ang["Theta"]
            phi = ang["Phi"]
            cursor = self.triggered_db.cursor()
            cursor.execute(
                """
                UPDATE triggered_searches
                SET RA = ?, DEC = ?, theta = ?, phi = ?
                WHERE ET_name = ?
                """,
                (ra, dec, theta, phi, ET_name),
            )
            self.triggered_db.commit()

            if ang["Is source visible"] == "No":
                print("Source not visible.")
                cift_message(f"{ET_name}: Source not visible.")
                cift_message(
                    f"Event {ET_name} is Earth Occulted.",
                    self.config["triggered_candidate"],
                )
                cursor.execute(
                    """
                    UPDATE triggered_searches
                    SET status = 'EarthOcculted'
                    WHERE ET_name = ?
                    """,
                    (ET_name,),
                )
                self.triggered_db.commit()
                cursor.close()
                return
        else:
            print("No RA/Dec provided. Skipping angle calculations.")

        if self.config_triggered["nature"] == "FRB":
            frb_status = True
        else:
            frb_status = False
        ref = time.time()
        superevent.get_spectrogram(frb=frb_status, triggered_search=True)
        print(f"Time taken to get spectrogram: {time.time() - ref:.2f} seconds")
        logger.info(f"Time taken to get spectrogram: {time.time() - ref:.2f} seconds")

        ref = time.time()
        superevent.get_t90(triggered_search=True)
        print(f"Time taken to get T90: {time.time() - ref:.2f} seconds")
        logger.info(f"Time taken to get T90: {time.time() - ref:.2f} seconds")

        best_stats = getattr(superevent, "best_t90_stats", {}) or {}
        czt_stats = best_stats.get("Z") or {}
        veto_stats = best_stats.get("V") or {}
        self.czt_t90 = czt_stats.get("t90", np.nan)
        self.veto_t90 = veto_stats.get("t90", np.nan)

        if (czt_stats and czt_stats.get("t90", np.nan) > 0) or (
            veto_stats and veto_stats.get("t90", np.nan) > 0
        ):
            cursor = self.triggered_db.cursor()
            cursor.execute(
                """
                UPDATE triggered_searches
                SET czt_t90 = ?, veto_t90 = ? , czt_t05 = ?,  czt_t95 = ? , czt_pre =?, czt_post= ?, czt_total_counts=?, czt_peak_rate =?,
                    czt_background_rate = ?, czt_t90_rejection_fraction = ?, czt_quadrants = ?,
                    veto_t05 = ?, veto_t95 = ?, veto_pre = ?, veto_post = ?,  veto_total_counts = ?, veto_peak_rate = ?, veto_background_rate = ?,
                    veto_t90_rejection_fraction = ?, veto_quadrants = ?, status = 'Detected'
                WHERE ET_name = ?
                """,
                (
                    czt_stats.get("t90", np.nan) if czt_stats else np.nan,
                    veto_stats.get("t90", np.nan) if veto_stats else np.nan,
                    czt_stats.get("t05", np.nan) if czt_stats else np.nan,
                    czt_stats.get("t95", np.nan) if czt_stats else np.nan,
                    czt_stats.get("pre_interval", np.nan) if czt_stats else np.nan,
                    czt_stats.get("post_interval", np.nan) if czt_stats else np.nan,
                    czt_stats.get("tot_counts", np.nan) if czt_stats else np.nan,
                    czt_stats.get("peak_rate", np.nan) if czt_stats else np.nan,
                    czt_stats.get("bkg_rate", np.nan) if czt_stats else np.nan,
                    (
                        czt_stats.get("Fraction of T90 measurements rejected", np.nan)
                        if czt_stats
                        else np.nan
                    ),
                    czt_stats.get("Quadrants Used", np.nan) if czt_stats else np.nan,
                    veto_stats.get("t05", np.nan) if veto_stats else np.nan,
                    veto_stats.get("t95", np.nan) if veto_stats else np.nan,
                    veto_stats.get("pre_interval", np.nan) if veto_stats else np.nan,
                    veto_stats.get("post_interval", np.nan) if veto_stats else np.nan,
                    veto_stats.get("tot_counts", np.nan) if veto_stats else np.nan,
                    veto_stats.get("peak_rate", np.nan) if veto_stats else np.nan,
                    veto_stats.get("bkg_rate", np.nan) if veto_stats else np.nan,
                    (
                        veto_stats.get("Fraction of T90 measurements rejected", np.nan)
                        if veto_stats
                        else np.nan
                    ),
                    veto_stats.get("Quadrants Used", np.nan) if veto_stats else np.nan,
                    ET_name,
                ),
            )

            self.triggered_db.commit()
            cursor.close()
            print(f"Updated T90 values in the database for {ET_name}")
        else:
            print(f"Both T90 values are NaN. Not updating the database for {ET_name}")
            cursor = self.triggered_db.cursor()
            cursor.execute(
                """
                UPDATE triggered_searches
                SET status = 'Notdetected'
                WHERE ET_name = ?
                """,
                (ET_name,),
            )
            self.triggered_db.commit()
            cursor.close()

        if self.config_triggered["nature"] == "GW":
            name = ET_name
            trigtime = self.triggertime
            skymap_path = self.config_triggered["skymap"]
            mkffile = self.orbit.mkf
            work_dir = f"{self.triggered_data_dir}/{year}/{name}/products/"
            os.makedirs(work_dir, exist_ok=True)
            generate_skymap_and_angles(
                name, trigtime, skymap_path, mkffile, work_dir, self.code_dir
            )

        cift_message(
            f"""New super event: http://{self.config['IP_address']}:{self.config['port']}/inspect_external_event_{ET_name}
UTC time: {self.triggertime.isot}""",
            self.config["triggered_candidate"],
        )
        upload_images_to_slack(
            f"{self.triggered_data_dir}/{year}/{ET_name}/products/",
            self.config["triggered_candidate"],
        )
        if superevent.coincidence != None:
            cift_message(
                f"Coincidence: http://{self.config['IP_address']}:{self.config['port']}/inspect_{superevent.coincidence}",
                self.config["triggered_candidate"],
            )
        if self.config_triggered["limits"] == "yes":
            try:
                print(f"Checking if cutoffs already exist in database.")
                cumsum_db = sqlite3.connect(self.orbit.db)
                cumsum_cursor = cumsum_db.cursor()

                cut_query = """
                    SELECT cutoff_A, cutoff_B, cutoff_C, cutoff_D FROM cumsum_cutoffs 
                    WHERE orbit = ?
                            """
                query_values = self.orbit.orbit
                cumsum_cursor.execute(cut_query, query_values)
                result = cumsum_cursor.fetchone()
            except sqlite3.Error as e:
                print(f"Error occurred while executing the query: {e}")

            if result:
                print(f"Cutoffs already exist in database.")
            else:
                # Run Cumsum algorithm
                algorithms = [Cumsum]
                for algorithm in algorithms:
                    algo_ob = algorithm(self.config, logger)
                    algo_ob.run(self.orbit, self.config["algo_plot_flag"])
                    logger.info(f"Time taken to run and plot {algorithm.__name__}")
