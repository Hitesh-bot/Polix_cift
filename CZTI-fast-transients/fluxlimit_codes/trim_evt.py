#!/usr/bin/env python3

import argparse
import numpy as np
from astropy.io import fits


def get_times(args, hdu):
    ts_ref = 1.0e12
    te_ref = 0.0
    for quad in range(1, 5):
        ts_data = np.min([np.min(hdu[quad].data['Time']), ts_ref])
        te_data = np.max([np.max(hdu[quad].data['Time']), te_ref])
    ts_user = args.ts
    te_user = args.te
    if (ts_data > ts_user) or (te_data < te_user):
        print("\nThe given values of tstart/tend are out of bound of that in file\n")
        raise SystemExit
    ts = np.max([ts_data, ts_user])
    te = np.min([te_data, te_user])
    return ts, te


def mask_bool(data, ts, te):
    times = data['Time']
    mask = (times>ts) & (times<te)
    return mask


def czti_time_to_mjd(t):
    mjd_ref = 55197
    t_in_days = t*u.s.to(u.day)
    time = Time(t_in_days + mjd_ref, format='mjd')
    return time.isot.split('T')


def trim(hdu, ts, te, name):
    for id in range(1, 8):
        data = hdu[id].data
        mask = mask_bool(data, ts, te)
        hdu[id].data = data[mask]
        hdu[id].header['NAXIS2'] = len(data[mask])
        hdu[id].header['TSTART'] = ts
        hdu[id].header['TSTARTI'] = int(ts)
        hdu[id].header['TSTARTF'] = ts - int(ts)
        hdu[id].header['TSTOP'] = te
        hdu[id].header['TSTOPI'] = int(te)
        hdu[id].header['TSTOPF'] = te - int(te)
        hdu[id].header['EXPOSURE'] = te - ts

    for i in range(len(hdu)):
        fits.append(name, hdu[i].data, header=hdu[i].header,\
            overwrite=True)
    return None


if __name__ == "__main__":

    parser = argparse.ArgumentParser(description='Snippet used to trim the event\
        file')
    parser.add_argument('infile', help='Input event file', type=str)
    parser.add_argument('--outname', help='Tag to be added to name of output\
        event file, eg:infile_(trim).evt', type=str, default='trim')
    parser.add_argument('ts', help='User defined start time in NuSTAR sec',
        type=float)
    parser.add_argument('te', help='User defined end time in NuSTAR sec',
        type=float)

    args = parser.parse_args()

    hdu = fits.open(args.infile, mode='update')

    ts, te = get_times(args, hdu)

    name = args.infile.split('.')[0] + '_{t}.'.format(t=args.outname) + args.infile.split('.')[1] 

    trim(hdu, ts, te, name)
