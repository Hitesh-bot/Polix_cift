from Orbit import Orbit
from SuperEvent import SuperEvent
import yaml
import sqlite3
import time
import logging
import os
import numpy as np
from slack_bot import cift_message, upload_images_to_slack

config_file = os.path.dirname(__file__) + "/config.yaml"


class EventHandler:

    def __init__(
        self, orbit: Orbit | None = None, obsname: tuple[str, int] | None = None
    ) -> None:

        with open(config_file, "r") as f:
            self.config = yaml.safe_load(f)

        if orbit is not None:
            self.orbit = orbit
            sevents = self.orbit.super_events
            self.logger = self.orbit.logger
        else:
            assert obsname is not None

            results_path = self.config["result_dir_format"].format(
                obsname[0], obsname[1]
            )
            os.makedirs(results_path, exist_ok=True)

            logger = logging.getLogger(f"cift.{obsname[1]}")
            logger.propagate = False
            logger.handlers.clear()

            log_handler = logging.FileHandler(f"{results_path}/logfile.log")
            log_handler.setLevel(logging.DEBUG)
            log_handler.setFormatter(
                logging.Formatter(
                    "[%(asctime)s] %(filename)s {%(module)s:%(funcName)s:%(lineno)d} %(levelname)s - %(message)s",
                    datefmt="%y-%m-%dT%H:%M:%S",
                )
            )
            logger.addHandler(log_handler)

            log_handler = logging.StreamHandler()
            log_handler.setLevel(logging.INFO)
            log_handler.setFormatter(
                logging.Formatter(
                    "[%(asctime)s] %(filename)s {%(module)s:%(funcName)s:%(lineno)d} %(levelname)s - %(message)s",
                    datefmt="%y-%m-%dT%H:%M:%S",
                )
            )
            logger.addHandler(log_handler)
            logger.setLevel(logging.DEBUG)

            self.orbit = Orbit(obsname[0], obsname[1], self.config, logger)
            self.logger = logger
            con = sqlite3.connect(self.orbit.db, timeout=20)
            cur = con.cursor()
            cur.execute(
                "SELECT * FROM superevents where orbit = ?;", (self.orbit.orbit,)
            )
            sevents = cur.fetchall()
            con.commit()
            cur.close()
            con.close()

        self.super_events = [
            SuperEvent(self.orbit, self.logger, *sevent) for sevent in sevents
        ]

    def process(self):

        for superevent in self.super_events:

            self.logger.info(f"Processing {superevent.eventid} \n")
            if superevent.time_since_saa < self.config['SAA_buffer_time'] or superevent.time_to_saa < self.config['SAA_buffer_time']:
                cift_message(f"Superevent {superevent.eventid} occurs within {self.config['SAA_buffer_time']}s of the start/end of the orbit. Skipping Processing.",self.config['blind_candidate'])
                continue
            cift_message(
                f"Orbit {self.orbit.orbit}: Processing {superevent.eventid}, UTC: {superevent.triggertime_isot} \n"
            )

            ref = time.time()
            superevent.get_spectrogram()
            self.logger.info(
                f"Time taken for spectrogram generation: {round(time.time()- ref, 2)}"
            )

            ref = time.time()
            #added and commented out by Hitesh for testing
            # try:
            #     superevent.get_t90()
            #     best_stats = getattr(superevent, "best_t90_stats", {}) or {}
            #     czt_stats = best_stats.get("Z") or {}
            #     veto_stats = best_stats.get("V") or {}
            #     self.czt_t90 = czt_stats.get("t90", np.nan)
            #     self.veto_t90 = veto_stats.get("t90", np.nan)
            # except Exception as e:
            #     self.logger.error(
            #         f"Error in T90 calculation for {superevent.eventid}: {e}"
            #     )
            #     continue
            try:

                superevent.get_t90()

                best_stats = getattr(
                    superevent,
                    "best_t90_stats",
                    {}
                ) or {}

                # =========================================
                # UPDATED FOR POLIX + CZTI COMPATIBILITY
                # Added by Hitesh
                # =========================================

                czt_stats = (
                    best_stats.get("P")
                    or best_stats.get("Z")
                    or {}
                )

                veto_stats = (
                    best_stats.get("V")
                    or {}
                )

                self.czt_t90 = czt_stats.get(
                    "t90",
                    np.nan
                )

                self.veto_t90 = veto_stats.get(
                    "t90",
                    np.nan
                )

                self.logger.info(
                    f"Loaded T90 values : "
                    f"CZT={self.czt_t90}, "
                    f"VETO={self.veto_t90}"
                )

            except Exception as e:

                import traceback

                self.logger.error(

                    f"\nError in T90 calculation for "
                    f"{superevent.eventid}: {e}\n"

                )

                traceback.print_exc()

                continue    #added by Hitesh
            ######
            # try:

            #     superevent.get_t90()

            #     best_stats = getattr(
            #         superevent,
            #         "best_t90_stats",
            #         {}
            #     ) or {}

            #     czt_stats = best_stats.get("Z") or {}

            #     veto_stats = best_stats.get("V") or {}

            #     self.czt_t90 = czt_stats.get(
            #         "t90",
            #         np.nan
            #     )

            #     self.veto_t90 = veto_stats.get(
            #         "t90",
            #         np.nan
            #     )

            # except Exception as e:

            #     import traceback

            #     self.logger.error(

            #         f"\nError in T90 calculation for "
            #         f"{superevent.eventid}: {e}\n"

            #     )

            #     traceback.print_exc()

            #     continue    #added by Hitesh
            self.logger.info(
                f"Time taken for t90 generation: {round(time.time()- ref, 2)}"
            )

            if (czt_stats and czt_stats.get("t90", np.nan) > 0) or (
                veto_stats and veto_stats.get("t90", np.nan) > 0
            ):
                con = sqlite3.connect(self.orbit.db, timeout=20)
                cur = con.cursor()
                cur.execute(
                    """
                    UPDATE superevents
                    SET czt_t90 = ?, veto_t90 = ? , czt_t05 = ?,  czt_t95 = ? , czt_pre =?, czt_post= ?, czt_total_counts=?, czt_peak_rate =?,
                        czt_background_rate = ?, czt_t90_rejection_fraction = ?, czt_quadrants_used = ?, czt_time_of_peak_rate = ?,
                        veto_t05 = ?, veto_t95 = ?, veto_pre = ?, veto_post = ?,  veto_total_counts = ?, veto_peak_rate = ?, veto_background_rate = ?,
                        veto_t90_rejection_fraction = ?, veto_quadrants_used = ?, veto_time_of_peak_rate = ?, tag = 'Detected'
                    WHERE super_eventid = ?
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
                            czt_stats.get(
                                "Fraction of T90 measurements rejected", np.nan
                            )
                            if czt_stats
                            else np.nan
                        ),
                        (
                            czt_stats.get("Quadrants Used", np.nan)
                            if czt_stats
                            else np.nan
                        ),
                        czt_stats.get("tpeak", np.nan) if czt_stats else np.nan,
                        veto_stats.get("t05", np.nan) if veto_stats else np.nan,
                        veto_stats.get("t95", np.nan) if veto_stats else np.nan,
                        (
                            veto_stats.get("pre_interval", np.nan)
                            if veto_stats
                            else np.nan
                        ),
                        (
                            veto_stats.get("post_interval", np.nan)
                            if veto_stats
                            else np.nan
                        ),
                        veto_stats.get("tot_counts", np.nan) if veto_stats else np.nan,
                        veto_stats.get("peak_rate", np.nan) if veto_stats else np.nan,
                        veto_stats.get("bkg_rate", np.nan) if veto_stats else np.nan,
                        (
                            veto_stats.get(
                                "Fraction of T90 measurements rejected", np.nan
                            )
                            if veto_stats
                            else np.nan
                        ),
                        (
                            veto_stats.get("Quadrants Used", np.nan)
                            if veto_stats
                            else np.nan
                        ),
                        veto_stats.get("tpeak", np.nan) if veto_stats else np.nan,
                        superevent.eventid,
                    ),
                )

                con.commit()
                cur.close()
                self.logger.info(
                    f"Updated T90 values in the database for {superevent.eventid}"
                )
            else:
                self.logger.info(
                    f"Both T90 values are NaN. Not updating the database for {superevent.eventid}"
                )
                con = sqlite3.connect(self.orbit.db, timeout=20)
                cur = con.cursor()
                cur.execute(
                    """
                    UPDATE superevents
                    SET tag = 'Not detected'
                    WHERE super_eventid = ?
                    """,
                    (superevent.eventid,),
                )
                con.commit()
                cur.close()

            con = sqlite3.connect(self.orbit.db, timeout=20)
            cur = con.cursor()
            #add time to saa and time sinsce last saa to the db
            cur.execute(
                """
                UPDATE superevents
                SET time_since_saa = ?, time_to_saa = ?
                WHERE super_eventid = ?
                """,
                (
                    superevent.time_since_saa,
                    superevent.time_to_saa,
                    superevent.eventid,
                ),
            )
            con.commit()
            cur.close()
            self.logger.info(f"Updated SAA values in the database for {superevent.eventid}")
            
            cift_message(
                f"""New super event:http://{self.config['IP_address']}:{self.config['port']}/inspect_{superevent.eventid}
UTC time: {superevent.triggertime_isot}
CZT T90: {self.czt_t90}
Veto T90: {self.veto_t90}
Time since last SAA: {int(superevent.time_since_saa)} s
Time to next SAA: {int(superevent.time_to_saa)} s""",
                self.config["blind_candidate"],
            )
            upload_images_to_slack(
                f"{self.orbit.result_dir}/events/{superevent.eventid}",
                self.config["blind_candidate"],
            )
            # if superevent.coincidence != None:
            #     cift_message(
            #         f"Coincidence: http://{self.config['IP_address']}:{self.config['port']}/inspect_external_event_{superevent.coincidence[:17]}",
            #         self.config["blind_candidate"],
            #     )
#by Hitesh
            if superevent.coincidence is not None:

                coincidence_id = str(
                    superevent.coincidence
                )

                cift_message(
                    f"Coincidence: http://{self.config['IP_address']}:{self.config['port']}/inspect_external_event_{coincidence_id[:17]}",
                    self.config["blind_candidate"],
                )            
            # ref = time.time()
            # superevent.astrosat_to_isot()
            # superevent.lcdata()
            # self.logger.info(f"Time taken for lcdata: {round(time.time()- ref, 2)}")

            # ref = time.time()
            # superevent.generate_event_page()
            # superevent.update_index()
            # self.logger.info(f"Time taken for event page: {round(time.time()- ref, 2)}")


if __name__ == "__main__":
    ob = EventHandler(obsname=("20231229_A13_072T01_9000006008_level2", 44660))
    ob.process()
