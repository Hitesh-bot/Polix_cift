import glob
import subprocess as subp
import argparse
from astropy.time import Time
import pandas as pd
from multiprocessing import Pool
import time
import tqdm
import itertools

from OrbitHandler import OrbitHandler

parser = argparse.ArgumentParser()
parser.add_argument("--tstart", type=str, help="Start time of orbits, in ISOT format")
parser.add_argument("--tend", type=str, help="End time of orbits, in ISOT format")
parser.add_argument("--orbitinfo", type=str, help="Path to orbit info file")
parser.add_argument("--obsname", type=str, help="Obsid_orbit")
parser.add_argument("script_path", type=str, help="Path to directory containing run_pipeline.py script")
parser.add_argument("mkfThreshold", type=str, help="Path to mkfThresholds_transients.txt file")
parser.add_argument("--ncores", type=int, default=4, help='Number of cores')
args = parser.parse_args()

if args.obsname is None:
    
    assert args.tstart is not None and args.tend is not None and args.orbitinfo is not None

    tstart = Time(args.tstart, format='isot')
    tend = Time(args.tend, format='isot')

    orbit_info = pd.read_csv(args.orbitinfo, nrows=10000, usecols=['obsname', 'tstart', 'tend'])

    orbit_info['tstart'] = list(map(lambda x: Time(x, format='isot'), orbit_info['tstart']))
    orbit_info['tend'] = list(map(lambda x: Time(x, format='isot'), orbit_info['tend']))
    orbit_info = orbit_info[(orbit_info['tstart'] > Time(args.tstart)) & (orbit_info['tend'] < Time(args.tend))]
    obsnames = orbit_info['obsname'].values

else:
    obsnames = [args.obsname]

orbits: dict[int, str] = {}

ref = time.time()
for obsname in obsnames:
    
    obsname: str
    ind = obsname.rfind('_')
    obsid = obsname[:ind]
    orbit = obsname[ind+1:]

    if orbit == "level2":
        continue
    
    # level1_datafolder = f"/data2/czti/level1/{obsid.replace('level2', 'level1')}/czti/orbit/{orbit}"
    level2_datafolder = f"/data2/czti/level2/{obsid}/czti/orbit/{orbit}"
    level1_datafolder = level2_datafolder.replace('level2', 'level1')
    
    # testfolder = f"/data2/czti/testarea/gaurav/cift2/data/{obsid}_{orbit}"
    level2_testfolder = f"/home/suryansh/data/level2/{obsid}/czti/orbit/{orbit}"
    level1_testfolder = level2_testfolder.replace('level2', 'level1')
    
    l1_file   = f"{level1_datafolder}/modeM0/*_level1.fits"
    ssl1_file = f"{level1_datafolder}/modeSS/*_level1.fits"
    tct_file  = f"{level1_datafolder}/aux/*_level1.tct"
    mkf_file  = f"{level2_datafolder}/*_level2.mkf"
    
    subp.call(f"mkdir -p {level1_testfolder}", shell=True)
    subp.call(f"mkdir -p {level2_testfolder}", shell=True)
    subp.call(f"mkdir -p {level2_testfolder}/modeM0", shell=True)
    
    qc = glob.glob(f"{level2_testfolder}/modeM0/*_quad_clean.evt")
    lt = glob.glob(f"{level2_testfolder}/modeM0/*_quad_livetime.fits")
    bp = glob.glob(f"{level2_testfolder}/modeM0/*_quad_badpix.fits")
    mkf = glob.glob(f"{level2_testfolder}/*mkf")

    if len(qc) != 0 and len(bp) != 0 and len(lt) != 0 and len(mkf) != 0:
        print(f"L2 data already present for orbit {orbit}")
        orbits[-1 * int(orbit)] = level2_testfolder
        continue

    l1 = glob.glob(f"{level1_testfolder}/modeM0/*{orbit}*_level1.fits")
    ssl1 = glob.glob(f"{level1_testfolder}/modeSS/*{orbit}*_level1.fits")
    tct = glob.glob(f"{level1_testfolder}/aux/*{orbit}*_level1.tct")

    if len(l1) > 0 and len(ssl1) > 0 and len(tct) > 0 and len(mkf) > 0:
        print(f"L1 data alreay present for orbit {orbit}")
        orbits[int(orbit)] = level2_testfolder
        continue

    print(f"Downloading \t{obsname}")
    subp.call(f"rsync -vzrutP cztipoc@192.168.11.37:{l1_file} {level1_testfolder}/modeM0/", shell=True)
    subp.call(f"rsync -vzrutP cztipoc@192.168.11.37:{ssl1_file} {level1_testfolder}/modeSS/", shell=True)
    subp.call(f"rsync -vzrutP cztipoc@192.168.11.37:{tct_file} {level1_testfolder}/aux/", shell=True)
    subp.call(f"rsync -vzrutP cztipoc@192.168.11.37:{mkf_file} {level2_testfolder}/", shell=True)
    
    
    if len(glob.glob(f"{level1_testfolder}/*/*")) + len(glob.glob(f"{level2_testfolder}/*.mkf")) < 4:
        print(f"Data missing \t{obsname}")
        continue
    
    l1_file   = glob.glob(f"{level1_testfolder}/modeM0/*_level1.fits")[0]
    ssl1_file = glob.glob(f"{level1_testfolder}/modeSS/*_level1.fits")[0]
    tct_file  = glob.glob(f"{level1_testfolder}/aux/*_level1.tct")[0]
    mkf_file  = glob.glob(f"{level2_testfolder}/*_level2.mkf")[0]
    
    subp.call(f"mv -f {l1_file} {l1_file.replace('cztM0', '_{}cztM0'.format(orbit))}", shell=True)
    subp.call(f"mv -f {ssl1_file} {ssl1_file.replace('cztSS', '_{}cztSS'.format(orbit))}", shell=True)
    subp.call(f"mv -f {tct_file} {tct_file.replace('czt_', '_{}czt_'.format(orbit))}", shell=True)
    
    orbits[int(orbit)] = level2_testfolder

print("Time taken to download data: ", round(time.time()-ref, 2))
for key, item in orbits.items():
    print(abs(key), item)

ref = time.time()

def process_orbit(tup):
    orbit, orbit_path, arg = tup

    if orbit > 0:    
        # print(f"python {arg.script_path}/run_pipeline.py --orbit {orbit} --mkfThreshold {arg.mkfThreshold} >> {orbit_path}/logfile.log 2>/dev/null")
        subp.call(f"python {arg.script_path}/run_pipeline.py --orbit {orbit} --mkfThreshold {arg.mkfThreshold} >> {orbit_path}/logfile.log 2>/dev/null", shell=True, cwd="/home/suryansh/data")
    # OrbitHandler(orbit_paths=[orbits[orbit]]).process()
    # print(f"python /home/suryansh/CZTI-fast-transients/blind_search/OrbitHandler.py --orbit_paths {orbit_path} 2>/dev/null")
    subp.call(f"python /home/suryansh/CZTI-fast-transients/blind_search/OrbitHandler.py --orbit_paths {orbit_path} 2>/dev/null", shell=True)

# with Pool(args.ncores) as p:
#     arguments = list(zip(orbits.keys(), orbits.values(), itertools.repeat(args)))
#     # a, b, c = arguments[0]
#     # print(a, b, c.tstart)
#     # p.map(process_orbit, arguments)
#     list(tqdm.tqdm(p.imap(process_orbit, arguments), total=len(orbits)))

for orb in orbits.keys():
    process_orbit((orb, orbits[orb], args))


print("Time taken to process data: ", round(time.time()-ref, 2))
