import yaml
import time
from Orbit import Orbit
from Algorithms import Algorithm, Cumsum, Nsigma, TopN, SumThreshold
from astropy.time import Time
from typing import Type
import pandas as pd
import glob
import traceback
import numpy as np
import argparse
from EventHandler import EventHandler
import logging
import os
import subprocess as subp
import requests
from triggeredsearches import TriggeredSearch
from slack_bot import cift_message

config_file = os.path.dirname(__file__) + '/config.yaml'

class OrbitHandler:

    def __init__(self, 
        obsnames: list[tuple[str, str]] | None = None, 
        starttime: str | None = None, 
        endtime: str | None = None,
    ) -> None:
        
        with open(config_file, 'r') as f:
            self.config = yaml.safe_load(f)
        
        self.detrend_plot = self.config["detrend_plot_flag"]
        self.algo_plot = self.config["algo_plot_flag"]
        
        if obsnames is not None:
            assert starttime is None and endtime is None
            self.obsnames: list[tuple[str, str]] = obsnames

        else:

            self.obsnames: list[tuple[str, str]] = []
            orbit_info = pd.read_csv(self.config['orbitinfo'], nrows=10000, usecols=['obsname', 'tstart', 'tend'])
            
            if starttime is not None and endtime is not None:
                orbit_info['tstart'] = list(map(lambda x: Time(x, format='isot'), orbit_info['tstart']))
                orbit_info['tend'] = list(map(lambda x: Time(x, format='isot'), orbit_info['tend']))
                orbit_info = orbit_info[(orbit_info['tstart'] > Time(starttime)) & (orbit_info['tend'] < Time(endtime))]
            
            candidate_obsnames: list[str] = list(orbit_info['obsname'].values)
            
            for obsname in candidate_obsnames:
                
                ind = obsname.rfind('_')
                obsid = obsname[:ind]
                orbit = obsname[ind+1:]
                try:
                    orbit_int = orbit
                    self.obsnames.append((obsid, orbit_int))
                except ValueError:
                    continue

    
    def process(self):

        time_arr = [time.time()]
        for (obsid, orbit) in self.obsnames:
            
            results_path = self.config['result_dir_format'].format(obsid, orbit)
            os.makedirs(results_path, exist_ok=True)
            
            logger = logging.getLogger(f"cift.{orbit}")
            logger.propagate = False
            logger.handlers.clear()

            log_handler = logging.FileHandler(f"{results_path}/logfile.log")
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
                
            try:
                
                orbit_ob = Orbit(obsid, orbit, self.config, logger)
                if self.config["level1_to_level2"]: 
                    ref = time.time()
                    logger.info(f"Time taken to convert level1 to level2: {round(time.time() - ref, 2)}")
                    continue
                logger.info(f"Processing orbit: {orbit}")
                cift_message(f"Processing orbit: {orbit}")
                               
                ref = time.time()
                orbit_ob.bin_and_store_data()
                logger.info(f"Time taken to bin and store data: {round(time.time() - ref, 2)}")
                
                if self.config["level1_to_lcs"]:
                    ref = time.time()
                    logger.info(f"Generated background substracted source spectrum and light curve")
                    cift_message(f"Generated background substracted source spectrum and light curve")
                    continue
                
                # orbit.remove_bad_quadrants()
                ref = time.time()
                orbit_ob.detrend_lcs()
                logger.info(f"Time taken to detrend lightcurves: {round(time.time() - ref, 2)}")
                
                if self.detrend_plot: 
                    ref = time.time()
                    orbit_ob.plot()
                    logger.info(f"Time taken to plot detrended lightcurves: {round(time.time() - ref, 2)}")
                    
                algorithms: list[Type[Algorithm]] = [Cumsum, Nsigma, TopN, SumThreshold]
                for algorithm in algorithms:
                    
                    ref = time.time()
                    algo_ob = algorithm(self.config, logger)
                    try:
                        algo_ob.run(orbit_ob, self.algo_plot)
                    except:
                        logger.warning(f"{algorithm.__name__} algorithm failed!!!")
                        cift_message(f"Orbit {orbit}: {algorithm.__name__} algorithm failed!!!")
                        continue
                    logger.info(f"Time taken to run and plot {algorithm.__name__}: {round(time.time() - ref, 2)}")
                
                ref = time.time()
                orbit_ob.create_superevents()
                orbit_ob.store_in_table()
                logger.info(f"Time taken to store in table: {round(time.time() - ref, 2)}")
                
                ref = time.time()
                ob = EventHandler(orbit=orbit_ob)
                ob.process()
                logger.info(f"Time taken to process super events: {round(time.time() - ref, 2)}")
                
                # orbit_ob.save_files()

            except Exception:
                print(traceback.format_exc())
        
        time_arr.append(time.time())
        time_arr = np.array(time_arr)
        logger.info(f"Total time taken: {round(time_arr[-1] - time_arr[0], 2)}")
        cift_message(f"Total time taken: {round(time_arr[-1] - time_arr[0], 2)}")
        logger.info(f"Average time per orbit: {round(np.mean(time_arr[1:] - time_arr[:-1]), 2)} \n")

def filter_obsname(obsname: str) -> bool:
    ind = obsname.rfind('_')
    obsid = obsname[:ind]
    orbit = obsname[ind+1:]
    try:
        int(orbit)
        return True
    except ValueError:
        return False
    
def get_obsid_and_orbit(obsname: str) -> tuple[str, str]:
    ind = obsname.rfind('_')
    obsid = obsname[:ind]
    orbit = obsname[ind+1:]
    return obsid, orbit     

if __name__ == "__main__":
    
    def getOrbitinfo(work_dir, download = True):
        subp.call(f"cd {work_dir}", shell=True)
        if download:
            print("Downloading the orbitinfo.csv file")
            orbitinfo_url = "https://web.iucaa.in/~astrosat/czti_dqr/orbitinfo.csv"
            # Uncomment to actually download:
            r = requests.get(orbitinfo_url)
            with open(f"{work_dir}/orbitinfo.csv", "wb") as f:
                f.write(r.content)

        orbitinfo = pd.read_csv(f"{work_dir}/orbitinfo.csv")
        print("Orbit info file read")

        def fix_times(time_array):
            time_array_colons = np.char.replace(time_array, "-", ":")
            time_array_isot = np.char.replace(time_array_colons, ":", "-", 2)
            return time_array_isot

        tstart = fix_times(np.array(orbitinfo["tstart"], "str"))
        tend = fix_times(np.array(orbitinfo["tend"], "str"))
        obsnames = np.array(orbitinfo["obsname"], "str")
        ind_not_combined = np.logical_not(np.char.endswith(obsnames, "level2"))

        return obsnames[ind_not_combined], tstart[ind_not_combined], tend[ind_not_combined]

    def find_orbits(triggerTime_UTC, work_dir, download = True, num_neighbours=5):
        triggertime_UTC = Time(triggerTime_UTC).isot
        obsnames, tstart, tend = getOrbitinfo(work_dir, download = True)

        ind_tend_greater = np.where(np.char.greater(tend, triggertime_UTC))[0]
        ind_tstart_lesser = np.where(np.char.less(tstart, triggertime_UTC))[0]
        matching_orbit_ind = np.intersect1d(ind_tend_greater, ind_tstart_lesser)

        if matching_orbit_ind.size == 0:
            cift_message(f"Orbit Not Found for trigger time {triggerTime_UTC}")
            raise Exception("Orbit Not Found")
        elif matching_orbit_ind.size > 1:
            print("Multiple Matching Orbits!")
        else:
            print("Orbit found")

        neighbouring_orbit_ind = np.append(
            np.arange(matching_orbit_ind.min(), matching_orbit_ind.min(), 1),
            np.arange(
                matching_orbit_ind.max() + 1,
                matching_orbit_ind.max() + num_neighbours + 1,
                1,
            ),
        )

        return obsnames[matching_orbit_ind], obsnames[neighbouring_orbit_ind]
    
    parser = argparse.ArgumentParser()
    parser.add_argument('--obsid', default=None)
    parser.add_argument('--obsnames', type = str, default=None, nargs='+')
    parser.add_argument('--triggertime', type = str, default=None, nargs = '+')
    args = parser.parse_args()
    
    if args.triggertime is not None:
        triggertime_str = args.triggertime[0]
        with open(config_file, 'r') as f:
            config = yaml.safe_load(f)
        work_dir = config['working_dir']
        print(f"Finding orbit for triggertime {triggertime_str}")
        
        obsid_main, _ = find_orbits(triggertime_str, work_dir)
        full_obsid = obsid_main[0] 

        if "_" in full_obsid:
            parts = full_obsid.rsplit("_", 1)
            obsid_base = parts[0]  
            orbit_number = parts[1]  
        else:
            raise ValueError(f"Unexpected obsid format: {full_obsid}")

        print(f"Obsname: {obsid_base}_{orbit_number}")

        ob =  TriggeredSearch(
            [(obsid_base, orbit_number)],
            triggertime_str,
        )
        ob.process()
        
    elif args.obsnames is not None:
        
        ob = OrbitHandler(list(map(get_obsid_and_orbit, filter(filter_obsname, args.obsnames))))
        ob.process()
        
    elif args.obsid is None:
        ob = OrbitHandler([("20240728_C09_004T04_9000006346_level2", 47767)])
        ob.process()
    
