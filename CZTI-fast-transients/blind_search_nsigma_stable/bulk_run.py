import os
import yaml
import glob
import argparse
import tqdm
import itertools
from multiprocessing import Pool
from OrbitHandler import OrbitHandler

if __name__ == "__main__":

    parser = argparse.ArgumentParser()
    parser.add_argument("--year", type=str, default='', help="Year(s) to run")
    parser.add_argument("--month", type=str, nargs='*', help="Month(s) to run")
    parser.add_argument("--day", type=str, nargs='*', help="Day(s) to run")
    parser.add_argument("--ncores", type=int, help="Number of parallel cores")
    args = parser.parse_args()

    # Prepare the data directory

    def filter_month(month: str) -> bool:
        return True if args.month is None else month in args.month

    def filter_day(day: str) -> bool:
        return True if args.day is None else day in args.day

    def filter_slew(obsid: str) -> bool:
        return 'SLEW' not in obsid 

    def filter_everything(path: str) -> bool:
        _, _, _, _, obsid, _ = path.strip('/').split('/')
        month = obsid[4:6]
        day = obsid[6:8]
        return filter_slew(obsid) and filter_month(month) and filter_day(day)

    all_orbits = list(tqdm.tqdm(filter(filter_everything, glob.iglob(f"/mnt/nas3_czti/czti_data/level1/{args.year}*/*/"))))

    def orbit_process(path: str):

        _, _, _, _, obsid, orbit = path.strip('/').split('/')
        ob = OrbitHandler(obsnames=[(obsid, int(orbit))])
        ob.process()

    if args.ncores == None:
        for orbit_path in all_orbits:
            orbit_process(orbit_path)
    else:

        with Pool(args.ncores) as p:
            list(tqdm.tqdm(p.imap(orbit_process, all_orbits), total=len(all_orbits)))
