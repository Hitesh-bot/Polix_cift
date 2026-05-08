import subprocess as subp
import argparse
import os, glob, time
import get_orbits
from astropy.time import Time
import astropy.units as u
import numpy as np
from astropy.io import fits
from astropy.table import Table, Column
# from ../make_lightcurves import make_detrended_lc

def get_vetocount(quad_clean):
    hdu = fits.open(quad_clean)
    tbl = Table(hdu[5].data)
    vetocount = np.sum(tbl['VetoSpec'][:,0:128], axis=1)
    tbl.add_column(Column(vetocount, name='VetoCount'))
    veto_lc = [tbl[tbl['QuadID'] == quad]['VetoCount'] for quad in range(4)]
    time = [tbl[tbl['QuadID'] == quad]['Time'] for quad in range(4)]

    new_time, new_veto_lc_all = [], []
    tmin = max(time[0][0],time[1][0],time[2][0],time[3][0])

    diff_tmin = [int((-time[0][0]+tmin)),int((-time[1][0]+tmin)),int((-time[2][0]+tmin)),int((-time[3][0]+tmin))]
    tmax = min(len(time[0])-diff_tmin[0],len(time[1])-diff_tmin[1],len(time[2])-diff_tmin[2],len(time[3])-diff_tmin[3])
    
    for i in range(4):
            new_time.append(time[i][diff_tmin[i]:(diff_tmin[i]+tmax)])
            new_veto_lc_all.append(veto_lc[i][diff_tmin[i]:(diff_tmin[i]+tmax)])
            
    return new_time, new_veto_lc_all


parser = argparse.ArgumentParser()
parser.add_argument("triggertime", help="Triggertime in ISOT, eg: 2024-04-08T00:10:00", type=str)
parser.add_argument("--bins", help="Binning for lightcurves. 'def' for 0.1, 1.0, 10.0; 'ipn' for 16ms multiples; 'all' for ALL", type=str, default='def')
parser.add_argument("--datafolder", help="path where the the data folder is located. e.g. /home/czti/grb_search/", type=str, default=None)
parser.add_argument("--override", help="Enter obsname to override dqr check", type=str, default=None)
args = parser.parse_args()

ttime = args.triggertime
print('Trigger time:', ttime)

if args.override:
    obsids = [args.override]
    print('Obsids:', obsids)
else: 
    obsids = get_orbits.find_orbits(ttime, '.', download=False)
    print('Obsids:', obsids[0])
    obsids = obsids[0]

for i,obsid in enumerate(obsids):
    # obsid = str(obsids[0][0])\
    print(i, obsid)
    # obsid = obsid[i]
    # orbit = orbits[0]
    orbit = int(obsid.split('_')[-1])
    obsid = '_'.join(obsid.split('_')[:-1])
    print('Orbit:', orbit)
    print('Obsid:', obsid)

    asat_time = (Time(ttime, format='isot', scale='utc') - Time('2010-01-01')).to(u.s) - 3*u.s

    folder = f'/home/czti/grb_search/data/{asat_time.value}/czti/orbit/{orbit}/'

    print('Folder:', folder)
    subp.call(f"mkdir -p {folder}", shell=True)

    if args.datafolder:
        quad_clean = glob.glob(f"{args.datafolder}/data/level2/{obsid}/czti/orbit/{orbit}_V1.0/modeM0/*quad_clean.evt")[0]
        badpix     = glob.glob(f"{args.datafolder}/data/level2/{obsid}/czti/orbit/{orbit}_V1.0/modeM0/*quad_badpix.fits")[0]
        livetime   = glob.glob(f"{args.datafolder}/data/level2/{obsid}/czti/orbit/{orbit}_V1.0/modeM0/*quad_livetime.fits")[0]
        mkffile    = glob.glob(f"{args.datafolder}/data/level2/{obsid}/czti/orbit/{orbit}_V1.0/*.mkf")[0]

    else:
        # files to be transferred = *quad_clean.evt, *quad_badpix.fits, *quad_livetime.fits, *.mkf
        subp.call(f"rsync -vzrutP cztipoc@192.168.11.37:/data2/czti/level2/{obsid}/czti/orbit/{orbit}/modeM0/*quad_clean.evt {folder}.", shell=True)
        subp.call(f"rsync -vzrutP cztipoc@192.168.11.37:/data2/czti/level2/{obsid}/czti/orbit/{orbit}/modeM0/*quad_badpix.fits {folder}.", shell=True)
        subp.call(f"rsync -vzrutP cztipoc@192.168.11.37:/data2/czti/level2/{obsid}/czti/orbit/{orbit}/modeM0/*quad_livetime.fits {folder}.", shell=True)
        subp.call(f"rsync -vzrutP cztipoc@192.168.11.37:/data2/czti/level2/{obsid}/czti/orbit/{orbit}/*.mkf {folder}.", shell=True)

        # Running LC generation codes - CZT
        quad_clean = glob.glob(folder+'*.evt')[0]
        mkffile    = glob.glob(folder+'*.mkf')[0]
        badpix     = glob.glob(folder+'*_badpix.fits')[0]
        livetime   = glob.glob(folder+'*_livetime.fits')[0]


    print("\nRunning LC generation for CZT (cztbindata_v3.0)")
    band, emin, emax = 0, 20, 200 #Refer the original 'make_lc_at_arun.py' code for different energy bands. Kept the 'band' variable to avoid the conflict in the 'run_t90.py' code.

    if args.bins == 'def':
        cbin = [0.1, 1.0, 10.0]
        vbin = [1.0, 10.0]
    elif args.bins == 'ipn':
        cbin = [0.016, 0.032, 0.064, 0.128, 0.256, 0.512, 1.024, 2.048, 4.096, 8.192, 16.384]
        vbin = [1.0, 10.0]
    elif args.bins == 'all':
        cbin = [0.016, 0.032, 0.064, 0.128, 0.256, 0.512, 1.024, 2.048, 4.096, 8.192, 16.384, 0.01, 0.1, 1.0, 10.0]
        vbin = [1.0, 2.0, 3.0, 5.0, 10.0]

    for tb in cbin:
        quad_weights = f"{folder}/quad_weights_{str(tb)}s.evt"
        quad_lc = f"{folder}/{orbit}_{str(tb)}_0"
        
        command = ['cztbindata',
                'inevtfile=' + quad_clean,
                'mkffile=' + mkffile,
                'badpixfile=' + badpix,
                'livetimefile=' + livetime,
                'outfile=' + quad_lc,
                'outputtype=' + "lc",
                'maskWeight=' + "n",
                'rasrc=' + "0.0",
                'decsrc=' + "0.0",
                'timebinsize=' + str(tb),
                'emin=' + str(emin),
                'emax=' + str(emax),
                'outevtfile=' + quad_weights,
                'badpixThreshold=' + "0",
                'quadsToProcess=' + "-",
                'generate_eventfile=' + "y",
                'clobber=' + "y",
                'history=' + "y",
                'debug=' + "n"]
        subp.call(command)

    print(f"\nLC generation for CZT done for {orbit} at {ttime}")

    veto_time, veto_lc = get_vetocount(quad_clean)
    
    for tb in vbin:
        lctable = Table()
        lctable['time'] = np.array(veto_time[0])

        for quad in range(4):
            lctable[f'counts{quad}'] = veto_lc[quad]

        tbin = np.trunc(veto_time[0]/tb)
        lctable_grouped = lctable.group_by(tbin)
        tbins = np.array(lctable_grouped['time'].groups.aggregate(np.mean))
        
        for quad in range(4):
            lcbinned = lctable_grouped[f'counts{quad}'].groups.aggregate(np.sum)
            lc = np.array(lcbinned, dtype="float64")
            c1 = fits.Column(name='time',array=tbins,format='D')
            c2 = fits.Column(name='orig_vetocts',array=lc,format='D')
            newtbl = fits.BinTableHDU.from_columns([c1,c2])
            newtbl.writeto(f"{folder}/{orbit}_veto_{str(tb)}_Q{quad}.fits",overwrite=True)

    print(f"\nLC generation for Veto done for {orbit} at {ttime}")
    
    # Remove the downloaded files 
    if args.datafolder == None:
        subp.call(f"rm -rfv {folder}/AS*", shell=True)