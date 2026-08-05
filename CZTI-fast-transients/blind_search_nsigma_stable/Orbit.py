import glob
import sqlite3
from astropy.io import fits
import numpy as np
import numpy.typing as npt
import os
from matplotlib.backends.backend_pdf import PdfPages

from Lightcurve import Lightcurve
from Detectors import Detector, CZT, Veto
from utils import list_to_str
from enum import Enum
from FileManager import FileManager
from astrosat_time import astrosat_to_isot, isot_to_astrosat
from slack_bot import cift_message

import logging
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from logging import Logger

ORB_STATUS = Enum('ORB_STATUS', 'INITIALIZED BINNED DETRENDED SUPEREVENTS STORED')    

class Orbit:
    """
    Class to handle data for a single orbit.
    
    NOTE: The processing has to follow the follwing order:
        __init__ -> bin_and_store_data (-> remove_bad_quadrants) -> detrend_lcs
        After this the algorithms are run on the detrended lightcurves
        and then -> create_superevents -> store_in_table
    
    NOTE: The type of self.lc is list[list[dict[tuple[float, int], Lightcurve]]]
        The first list is for the detectors, the second list is for the splits 
        and the dict is for the time and energy bins i.e., for a given detector, 
        split, time bin and energy bin, we have a Lightcurve object that stores the data for all the quadrants
    
    Attributes:
        data_dir: str - Path to the orbit data
        orbit: int - Orbit number
        obsid: str - Observation ID
        result_dir: str - Path to store the results
        mkf: str - Path to the mkf file
        quad_clean: str - Path to the quad_clean file
        quad_livetime: str - Path to the quad_livetime file
        quad_badpix: str - Path to the quad_badpix file
        db: str - Path to the database
        SAA_buffer_time: float - Buffer time around SAA
        SAA_min_time: float - Minimum time for SAA
        superevent_group_time: float - Time to group events for a superevent
        starttime: float - Start time of the orbit
        endtime: float - End time of the orbit
        saa_start: list[float] - Start times of SAA
        saa_end: list[float] - End times of SAA
        split_start: list[float] - Start times of good windows
        split_end: list[float] - End times of good windows
        num_splits: int - Number of good windows
        dets: list[Detector] - List of detectors
        lc: list[list[dict[tuple[float, int], Lightcurve]]] - List of lightcurves
        events: list[list] - List of events
        super_events: list[list] - List of superevents
    
    Methods:
        __init__: Initialize the class
        __repr__: Print the class
        run_czt_pipeline: Run the CZT pipeline (NotImplemented)
        initialize: Initialize the class
        find_saa: Find SAA using the vetocounter in the mkffile
        bin_and_store_data: Stores the binned lcs in self.lc
        split_on_SAA: Splits the data in the good windows
        align_data_with_time: Aligns the data with time
        remove_bad_quadrants: Removes bad quadrants from the data
        detrend_lcs: Detrends the lcs
    """
    
    def __init__(self, obsid: str, orbit: str, config: dict, logger: "Logger | None" = None) -> None:
        """
        Initialize the Orbit class using the config file 
        Args:
            obsid (str): Observation ID
            orbit (int): Orbit number
            config (dict): dictionary containing the parsed config file
            logger (Logger): Logger object
        
        Returns:
            None
        """

        self.obsid = obsid
        self.orbit = orbit
        self.data_dir = config['data_dir_format'].format(obsid, orbit)
        self.result_dir = config['result_dir_format'].format(obsid, orbit)
        self.leve1_to_level2 = config['level1_to_level2']
        
        os.makedirs(self.result_dir, exist_ok=True)
        
        if logger is None:
            
            logger = logging.getLogger(f"cift.{self.orbit}")
            logger.propagate = False
            logger.handlers.clear()

            log_handler = logging.FileHandler(f"{self.result_dir}/logfile.log")
            log_handler.setLevel(logging.DEBUG)
            log_handler.setFormatter(
                logging.Formatter(
                    '[%(asctime)s] %(filename)s {%(module)s:%(funcName)s:%(lineno)d} %(levelname)s - %(message)s'
                    , datefmt='%y-%m-%dT%H:%M:%S'
                )
            )
            logger.addHandler(log_handler)            
            
            log_handler = logging.StreamHandler()
            log_handler.setLevel(logging.INFO)
            log_handler.setFormatter(
                logging.Formatter(
                    '[%(asctime)s] %(filename)s {%(module)s:%(funcName)s:%(lineno)d} %(levelname)s - %(message)s'
                    , datefmt='%y-%m-%dT%H:%M:%S'
                )
            )
            logger.addHandler(log_handler)
            logger.setLevel(logging.DEBUG)
            
        self.logger = logger
        
        self.filemanager = FileManager(self.obsid, self.orbit, config, logger)
        
        if not self.filemanager.download():
            self.logger.error(f"Error downloading data for {self.obsid}_{self.orbit}")
            cift_message(f"Error downloading data for {self.obsid}_{self.orbit}")
            raise RuntimeError(f"Error downloading data for {self.obsid}_{self.orbit}")
        self.logger.info(f"Downloaded data for {self.obsid}_{self.orbit}")
        cift_message(f"Downloaded data for {self.obsid}_{self.orbit}")    
        if not self.filemanager.run_pipeline():
            self.logger.error(f"Error running pipeline for {self.obsid}_{self.orbit}")
            cift_message(f"Error running pipeline for {self.obsid}_{self.orbit}")
            raise RuntimeError(f"Error running pipeline for {self.obsid}_{self.orbit}")
        self.logger.info(f"Ran pipeline for {self.obsid}_{self.orbit}")
        cift_message(f"Ran pipeline for {self.obsid}_{self.orbit}")
        if self.leve1_to_level2:
            return
        self.obsid = self.obsid.replace("level1", "level2") # FIXME: This is a temporary fix, for files in NAS3
        self.data_dir = self.data_dir.replace("level1", "level2") # FIXME: This is a temporary fix, for files in NAS3
        self.result_dir = self.result_dir.replace("level1", "level2") # FIXME: This is a temporary fix, for files in NAS3
        
        self.mkf = glob.glob(f"{self.data_dir}/*.mkf")[0]
        self.quad_clean = glob.glob(f"{self.data_dir}/modeM0/*_quad_clean.evt")[0]
        self.quad_livetime = glob.glob(f"{self.data_dir}/modeM0/*_quad_livetime.fits")[0]
        self.quad_badpix = glob.glob(f"{self.data_dir}/modeM0/*_quad_badpix.fits")[0] 
        
        self.logger.debug(f"mkf: {self.mkf}")
        self.logger.debug(f"quad_clean: {self.quad_clean}")
        self.logger.debug(f"quad_livetime: {self.quad_livetime}")
        self.logger.debug(f"quad_badpix: {self.quad_badpix}")

        self.db: str = config['db']
        self.SAA_buffer_time: float = config['SAA_buffer_time']
        self.split_min_time: float = config['split_min_time']
        self.superevent_group_time: float = config['superevent_group_time']
        self.tdb: str = config['triggered_db']
        
        self.initialize()

        self.dets: list[Detector] = [CZT(config, logger), Veto(config, logger)]

        self.lc: list[list[dict[tuple[float, int], Lightcurve]]] = []

        self.events: list[list] = []
        self.super_events: list[list] = []
        self.event_map: list[list] = []
        
        self.status: ORB_STATUS = ORB_STATUS.INITIALIZED

    def __repr__(self) -> str:
        """
        Returns:
            str: A representation of the class
        """
        to_print = (f"Orbit: {self.orbit}\n"
            + f"Path: {self.data_dir}\n"
            + f"Start time: {self.starttime}\n"
            + f"End time: {self.endtime}\n"
            + f"SAA times: {list_to_str(list(zip(self.saa_start, self.saa_end)))}\n"
            + f"Number of splits: {self.num_splits}\n"
            + f"Splits: {list_to_str(list(zip(self.split_start, self.split_end)))}\n"
        )
        return to_print
    
    def run_czt_pipeline(self) -> None:
        assert False, "NotImplemented"
    
    def initialize(self) -> None:
        """
        Uses the mkf file to find the start and end times of the orbit, the SAA times and the good windows.
        """

        mkf_hdul = fits.open(self.mkf, mode="readonly", memmap=False)
        time = np.array(mkf_hdul[1].data['TIME'])                       #type: ignore
        assert np.all(time[:-1] < time[1:])
        
        self.starttime = time[0]
        self.endtime = time[-1]

        self.logger.info(f"Start time: {self.starttime}")
        self.logger.info(f"End time: {self.endtime}")

        left_ind, right_ind = self.find_saa(mkf_hdul)
        mkf_hdul.close()

        self.saa_start = []
        self.saa_end = []
        
        # Increase the window for SAA
        for left_index in left_ind:
                self.saa_start.append(time[max(0, int(left_index - self.SAA_buffer_time))])
        for right_index in right_ind:
                self.saa_end.append(time[min(len(time) - 1, int(right_index + self.SAA_buffer_time))]) 
        
        # List manipulation to find the good windows (splits)
        self.split_start = [self.starttime]
        self.split_end = []
        for t in self.saa_end:
            self.split_start.append(t)
        for t in self.saa_start:
            self.split_end.append(t)
        self.split_end.append(self.endtime)

        for i in reversed(range(len(self.split_start))):
            if self.split_end[i] - self.split_start[i] < self.split_min_time:
                self.split_start.pop(i)
                self.split_end.pop(i)
        
        self.num_splits = len(self.split_start)
        
        self.logger.info(f"SAA times: {list_to_str(list(zip(self.saa_start, self.saa_end)))}")
        self.logger.info(f"Number of splits: {self.num_splits}")
        self.logger.info(f"Splits: {list_to_str(list(zip(self.split_start, self.split_end)))}")
    
    def find_saa(self, mkf_hdul) -> tuple[list[int], list[int]]:
        """
        Args:
            mkf_hdul (fits.HDUList): The mkf file object

        Returns:
            tuple[list[int], list[int]]: Lists of start and end indices of SAA in the mkf time
        """
        veto: npt.NDArray = np.round(
            mkf_hdul[1].data['Q1_VetoCounter']
            + mkf_hdul[1].data['Q2_VetoCounter']
            + mkf_hdul[1].data['Q3_VetoCounter']
            + mkf_hdul[1].data['Q4_VetoCounter']
        )
        diff = (veto[1:] - veto[:-1]).astype(np.int32)

        # left_indices = []
        # right_indices = []
        # if diff[0] == 0 and diff[1] == 0: left_indices.append(0)
        # for i in range(1,len(diff)-1):
            
        #     if diff[i] == 0 and diff[i-1] == 0 and diff[i+1] == 0: continue # => betwween SAA
        #     if diff[i] == 0 and diff[i-1] == 0: right_indices.append(i)     # => end of SAA
        #     if diff[i] == 0 and diff[i+1] == 0: left_indices.append(i)      # => start of SAA
            
        # if diff[-1] == 0 and diff[-2] == 0: right_indices.append(len(diff)-1)
        # assert len(left_indices) == len(right_indices)

        #changes pushed by sandesh 26-Nov-25
        
        left_indices = []
        right_indices = []

        min_len = 10  # require at least 10 consecutive zeros
        n = len(diff)
        i = 0

        while i < n:
            if diff[i] == 0:
                # start of a zero-run
                start = i
                
                # move forward until diff != 0 or end-of-array
                while i < n and diff[i] == 0:
                    i += 1
                
                end = i - 1  # last zero
                
                # check run length
                if (end - start + 1) >= min_len:
                    left_indices.append(start)
                    right_indices.append(end)
            else:
                i += 1

        assert len(left_indices) == len(right_indices)

        return left_indices, right_indices

    def find_split(self, time: float) -> int:
        
        for i in range(self.num_splits):
            if self.split_start[i] <= time and time <= self.split_end[i]:
                return i
            
        # If the time is not inside any split
        return -1

    def bin_and_store_data(self) -> None:
        """
        Bins the data and stores the lightcurves in self.lc for every detector
        """

        os.makedirs(f"{self.result_dir}/lcs", exist_ok=True)

        for det in self.dets:
            
            # The detector object bins the data and stores the lightcurves in the object itself
            self.lc.append(det.get_binned_lc(self))
        
        self.status = ORB_STATUS.BINNED
    
    def split_on_SAA(self, time_arr: npt.NDArray, rate_arrs: list[npt.NDArray], mask_arrs: list[npt.NDArray] | None = None) -> list[tuple[npt.NDArray, npt.NDArray, npt.NDArray]]:
        """
        NOTE: Mask arrays are optional, if not provided, they are assumed to be all zeros
            and also split accordingly
            
        Args:
            time_arr (npt.NDArray): A common time array for all the rate arrays
            rate_arrs (list[npt.NDArray]): The list of rate arrays that need to be split
            mask_arrs (list[npt.NDArray], optional): The list of mask arrays that need to be split

        Returns:
            list[tuple[npt.NDArray, npt.NDArray, npt.NDArray]]: List of different splits, 
            and each split is a tuple of time array, a 2d numpy array of rate arrays,
            and a 2d numpy array of mask of the rate arrays
        """
        
        if mask_arrs is None:
            mask_arrs = [np.zeros_like(rate, dtype=bool) for rate in rate_arrs]
            
        lcs = []
        for start, end in zip(self.split_start, self.split_end):
            lind = np.searchsorted(time_arr, start, side="right")
            rind = np.searchsorted(time_arr, end, side="left")
            
            lcs.append((time_arr[lind:rind], np.array([rate[lind: rind] for rate in rate_arrs]), np.array([mask[lind: rind] for mask in mask_arrs])))
        
        assert len(lcs) == self.num_splits
        return lcs

    def align_data_with_time(self, time_arrs: list[npt.NDArray], rate_arrs: list[npt.NDArray], mask_arrs: list[npt.NDArray] | None = None) -> tuple[npt.NDArray, list[npt.NDArray], list[npt.NDArray] | None]:
        """
        Args:
            time_arrs (list[npt.NDArray]): Time array for each quadrant
            rate_arrs (list[npt.NDArray]): Rate array for each quadrant
            mask_arrs (list[npt.NDArray], optional): Mask array for each quadrant

        Returns:
            tuple[npt.NDArray, list[npt.NDArray], list[npt.NDArray]]: A common time array and the rate and mask arrays aligned with it
        """
            
        min_time = max([time[0] for time in time_arrs])
        max_time = min([time[-1] for time in time_arrs])
        
        for i, time in enumerate(time_arrs):
            lind = np.searchsorted(time, min_time, side='right')
            rind = np.searchsorted(time, max_time, side='left')
            
            time_arrs[i] = time[lind:rind]
            rate_arrs[i] = rate_arrs[i][lind:rind]
            if mask_arrs is not None: 
                mask_arrs[i] = mask_arrs[i][lind:rind]

        return time_arrs[0], rate_arrs, mask_arrs
    
    def remove_bad_quadrants(self) -> None:
        """
        Removes bad quadrants from the data
        """
        ### NOT IMPLEMENTED YET
        for i, det in enumerate(self.dets):
            bad_quads = []
            for split in range(self.num_splits):
                for tbin in det.time_bins:
                    for ebin in det.energy_bands.keys():
                        self.lc[i][split][tbin, ebin] = self.lc[i][split][tbin, ebin].remove_bad_quads(bad_quads)
    
    def detrend_lcs(self) -> None:
        """
        Detrends the lightcurves
        """
        for i, det in enumerate(self.dets):
            for split in range(self.num_splits):
                for tbin in det.time_bins:
                    for ebin in det.energy_bands.keys():
                        self.lc[i][split][tbin, ebin].detrend()
        
        self.status = ORB_STATUS.DETRENDED

    def plot(self) -> None:
        """
        Plots the Lightcurves, showing how the detrending has worked
        """
        os.makedirs(f"{self.result_dir}/plots/detrend", exist_ok=True)
        for i, det in enumerate(self.dets):
            for split in range(self.num_splits):
                for tbin in det.time_bins:
                    pdf = PdfPages(f"{self.result_dir}/plots/detrend/plot_{split}_{det.__class__.__name__}_{tbin}.pdf")
                    for ebin in det.energy_bands.keys():
                        self.lc[i][split][tbin, ebin].plot(pdf)
                    pdf.close()
    
    def create_superevents(self) -> None:
        """
        Sorts the events and groups them into superevents
        """
        cleaned = []
        for ev in self.events:
            is_veto = ev[0][2] == 'V'           # detector ID is 3rd char of eventid
            det_quads = ev[6]
            if isinstance(det_quads, str):
                try:
                    det_quads = det_quads.strip("[]").split(',')
                except Exception:
                    det_quads = []
            if is_veto and len(det_quads[0]) <= 3:
                continue                        # skip 2 quad Veto event
            cleaned.append(ev)
        self.events = cleaned
        
        if len(self.events) == 0:
            return
        
        # Sort the events by trigger time, which is index 1
        self.events.sort(key=lambda x: x[1])
        trigger_times = np.array([event[1] for event in self.events])

        grouped_trigger_times = []
        if len(trigger_times) == 1:
            grouped_trigger_times.append([trigger_times[0]])
            
        else:
            # The grouping is done based on the time difference between the events
            # Any two events that are <= superevent_group_time apart are grouped together
            # NOTE: This can lead to pretty far events being grouped together, as there is no limit
            deltas = trigger_times[1:] - trigger_times[:-1]
            boundaries = 1 + np.where(deltas > self.superevent_group_time)[0]
            boundaries = np.concatenate([[0],boundaries])
            boundaries = np.concatenate([boundaries,[len(trigger_times)]])
            for i in range(len(boundaries)-1):
                grouped_trigger_times.append(trigger_times[boundaries[i]:boundaries[i+1]])
            print(grouped_trigger_times)
        # We calculate the contenets for the superevnts based on the grouped_trigger_times
        ind = 0
        for group in grouped_trigger_times:
            super_event = ['S'+str(group[0]), group[0].item()]
            evtids = [event[0] for event in self.events[ind:ind+len(group)]]

            flag_sumth_v = False
            flag_topn_v = False
            flag_topn_z = False
            for i in evtids:
                if i[2] == 'V' and i[1] == 'S' and not flag_topn_v and not flag_topn_z:
                    flag_sumth_v = True
                elif i[2] == 'V' and i[1] == 'T' and not flag_sumth_v and not flag_topn_z:
                    flag_topn_v = True
                elif i[2] == 'Z' and i[1] == 'T' and not flag_sumth_v and not flag_topn_v:
                    flag_topn_z = True
                else:
                    flag_sumth_v = False
                    flag_topn_v = False
                    flag_topn_z = False
                    break
                
            if flag_sumth_v or flag_topn_v or flag_topn_z:
                ind += len(group)
                continue

            super_event.append(len(group))
            super_event.append(self.orbit)
            super_event.append(self.data_dir)
            self.super_events.append(super_event)
            ind += len(group)
            for evtid in evtids:
                self.event_map.append([evtid, super_event[0]])
        
        self.status = ORB_STATUS.SUPEREVENTS

        #  # --- BEGIN: Exclude TopN-only events ---
        # # Map from trigger time to set of algorithms that detected it
        
        # event_algos = {}
        # for event in self.events:
        #     algo_id = event[0][:2]  # e.g., 'ET' for TopN, 'EC' for Cumsum, etc.
        #     trig_time = event[1]
        #     if trig_time not in event_algos:
        #         event_algos[trig_time] = set()
        #     event_algos[trig_time].add(algo_id)

        # # Filter out events where only TopN ('ET') detected the event

        # filtered_events = []
        # for event in self.events:
        #     algo_id = event[0][:2]
        #     trig_time = event[1]
        #     if event_algos[trig_time] == {'ET'}:
        #         continue  # Exclude TopN-only
        #     filtered_events.append(event)
        # self.events = filtered_events

        # --- END: Exclude TopN-only events ---

    def store_in_table(self) -> None:
        """
        Creates the orbits table, events table for each detector and the superevents table,
        stores the orbit information, events and superevents in the respective tables
        """
        
        # Very ugly function, but does the job of creating the tables, writing the insert commands and inserting the data
        # for the orbits, events, superevents and event_map tables
        
        orbit_table_cmd = ("CREATE TABLE IF NOT EXISTS orbits ( \n"
            + "\torbit int, \n"
            + "\tobsid text, \n"
            + "\tdata_path text, \n"
            + "\tlc_path text, \n"
            + "\tstarttime real, \n"
            + "\tendtime real, \n"
            + "\tsaa_windows text, \n"
            + "\tgood_windows text")
        
        for det in self.dets:
            orbit_table_cmd += (", \n" 
                + f"\t{det.__class__.__name__.lower()}_time_bins text, \n"
                + f"\t{det.__class__.__name__.lower()}_energy_bins text, \n"
                + f"\t{det.__class__.__name__.lower()}_good_quadrants text")
        
        orbit_table_cmd += ", \n\ttag text, \n\tPRIMARY KEY(obsid, orbit));"
        
        con = sqlite3.connect(self.db, timeout=20)
        cur = con.cursor()
        cur.execute(orbit_table_cmd)
        con.commit()
        cur.close()
        con.close()

        orbit_insert_cmd = "INSERT OR IGNORE INTO orbits (orbit, obsid, data_path, lc_path, starttime, endtime, saa_windows, good_windows"
        num = 8
        for det in self.dets:
            orbit_insert_cmd += f", {det.__class__.__name__.lower()}_time_bins, {det.__class__.__name__.lower()}_energy_bins, {det.__class__.__name__.lower()}_good_quadrants"
            num += 3
        orbit_insert_cmd += ") VALUES (" + ",".join(["?"]*num) + ")"
        
        orbit_insert_data = [self.orbit, self.obsid, self.data_dir, self.result_dir, self.starttime, self.endtime,
            list_to_str(list(zip(self.saa_start, self.saa_end))), list_to_str(list(zip(self.split_start, self.split_end)))]
        for det in self.dets:
            orbit_insert_data.extend([list_to_str(det.time_bins), list_to_str(list(det.energy_bands.keys())), list_to_str(det.quadrants)])

        con = sqlite3.connect(self.db, timeout=20)
        cur = con.cursor()
        cur.execute(orbit_insert_cmd, orbit_insert_data)
        self.logger.info(f"Added orbit {self.orbit}")
        con.commit()
        cur.close()
        con.close()

        for det in self.dets:
            det_table_cmd = (f"CREATE TABLE IF NOT EXISTS {det.__class__.__name__.lower()}_events ( \n"
                + "\teventid text, \n"
                + "\ttriggertime real, \n"
                + "\ttriggertime_isot text, \n"
                + "\talgorithm text, \n"
                + "\torbit int, \n"
                + "\ttime_bin real, \n"
                + "\ttotal_significance real, \n"
                + "\tband_significances text, \n"
                + "\tdet_quads text, \n"
                + "\tbad_quads text, \n"
                + "\tpeak_maps text, \n"
                + "\tPRIMARY KEY(eventid, time_bin));")

            con = sqlite3.connect(self.db, timeout=20)
            cur = con.cursor()
            cur.execute(det_table_cmd)
            con.commit()
            cur.close()
            con.close()

        self.logger.info(f"Adding {len(self.events)} events")
        for det in self.dets:
            num = 11
            det_insert_cmd = (f"INSERT OR IGNORE INTO {det.__class__.__name__.lower()}_events (eventid, triggertime, orbit, time_bin, "
                + "total_significance, band_significances, det_quads, bad_quads, peak_maps, triggertime_isot, algorithm"
                + ") VALUES (" + ",".join(["?"]*num) + ")")

            con = sqlite3.connect(self.db, timeout=20)
            cur = con.cursor()
            self.logger.info(f"Adding events for detector {det.__class__.__name__} and the events are:{self.events}")
            for event in self.events:
                if(event[0][2] == det.id):
                    self.logger.info(f"Detected {event}")
                    temp = [astrosat_to_isot(event[1]), event[0][1], event[10] if len(event) > 10 else None]
                    event.extend(temp)
                    cur.execute(det_insert_cmd, event)
            con.commit()
            cur.close()
            con.close()
        
        sevent_table_cmd = (f"CREATE TABLE IF NOT EXISTS superevents ( \n"
            + "\tsuper_eventid text, \n"
            + "\ttriggertime real, \n"
            + "\ttriggertime_isot text, \n"
            + "\tnum_events integer, \n"
            + "\torbit text, \n"
            + "\torbit_path text, \n"
            + "\ttag text, \n"
            + "\tcoincidences text, \n"
            + "\tczt_t90 real, \n"
            + "\tveto_t90 real, \n"
            + "\tczt_t05 real, \n"
            + "\tczt_t95 real, \n"
            + "\tczt_pre real, \n"
            + "\tczt_post real, \n"
            + "\tczt_total_counts integer, \n"
            + "\tczt_peak_rate real,  \n"
            + "\tczt_background_rate real, \n"
            + "\tczt_t90_rejection_fraction real, \n"
            + "\tczt_quadrants_used text,  \n"
            + "\tczt_time_of_peak_rate text, \n"
            + "\tlink_to_products text, \n"
            + "\tveto_t05 real, \n"
            + "\tveto_t95 real, \n"
            + "\tveto_pre real, \n"
            + "\tveto_post real, \n"
            + "\tveto_total_counts integer, \n"
            + "\tveto_peak_rate real,  \n"
            + "\tveto_background_rate real, \n"
            + "\tveto_t90_rejection_fraction real, \n"
            + "\tveto_quadrants_used text,  \n"
            + "\tveto_time_of_peak_rate text, \n"
            + "\tstatus text, \n"
            + "\ttime_since_saa real, \n"
            + "\ttime_to_saa real, \n"
            + "\tPRIMARY KEY (super_eventid));")
        
        con = sqlite3.connect(self.db, timeout=20)
        cur = con.cursor()
        cur.execute(sevent_table_cmd)
        con.commit()
        cur.close()
        con.close()

        sevent_insert_cmd = """INSERT OR REPLACE INTO superevents (super_eventid, triggertime, num_events, orbit, orbit_path, triggertime_isot, coincidences)
            VALUES (?,?,?,?,?,?,?)"""
        
        self.logger.info(f"Adding {len(self.super_events)} superevents")
        cift_message(f"Orbit {self.orbit}: Adding {len(self.super_events)} superevents")
        #Inserting notice coincidences into the database
        tdb = sqlite3.connect(self.tdb)
        t_cur = tdb.cursor()
        con = sqlite3.connect(self.db, timeout=20)
        cur = con.cursor()
        for super_event in self.super_events:
            try:
                t_cur.execute('''
                            UPDATE triggered_searches
                            SET blindsearch_coincidences = ? 
                            WHERE (? - 50.0 < triggertime) AND (triggertime < ? + 50.0)''',
                            (super_event[0],super_event[1],super_event[1])
                            )
                
                t_cur.execute('''
                            SELECT ET_name
                            FROM triggered_searches
                            WHERE (? - 50.0 < triggertime) AND (triggertime < ? + 50.0)
                            ''',
                            (super_event[1],super_event[1])
                            )            
                
                coincidence_list = t_cur.fetchall()
            except:
                coincidence_list = []

            if len(coincidence_list) == 0:
                coincidence_str = None
            else:
                coincidence = []
                for i in coincidence_list:
                    coincidence.append(i[0])  # i is a tuple, so we take the first element
                coincidence_str = ', '.join(coincidence)
            
            super_event.append(astrosat_to_isot(super_event[1]))
            super_event.append(coincidence_str)
            self.logger.info(f"Detected {super_event}")
            cur.execute(sevent_insert_cmd, super_event)
        tdb.commit()
        con.commit()
        tdb.close()
        con.close()
        
        event_map_table_cmd = (f"CREATE TABLE IF NOT EXISTS event_map ( \n"
            + "\teventid text, \n"
            + "\tsuper_eventid text, \n"
            + "\tPRIMARY KEY (eventid), \n"
            + "\tFOREIGN KEY (super_eventid) REFERENCES superevents);")
        
        con = sqlite3.connect(self.db, timeout=20)
        cur = con.cursor()
        cur.execute(event_map_table_cmd)
        con.commit()
        cur.close()
        con.close()
        
        event_map_insert_cmd = """INSERT OR IGNORE INTO event_map (eventid, super_eventid)
            VALUES (?,?)"""
        
        con = sqlite3.connect(self.db, timeout=20)
        cur = con.cursor()
        for event_map in self.event_map:
            cur.execute(event_map_insert_cmd, event_map)
        con.commit()
        cur.close()
        con.close()
    
        self.status = ORB_STATUS.STORED

    def save_files(self):

        self.filemanager.save_to_local(self.data_dir, self.result_dir)
