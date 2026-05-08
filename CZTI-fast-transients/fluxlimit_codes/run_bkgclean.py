#!/usr/bin/env python2.7

import glob, os, bkgclean, subprocess as subp
import argparse
import numpy as np
#Parser for FAR and timespan values
parser = argparse.ArgumentParser()
parser.add_argument("-b", "--tbin", help="Binning time for data, default=[0.1, 1.0, 10.0]", action='append')
parser.add_argument("--far", help="False alarm rate for individual quadrant, from 0 to 1. Default=0.1", type=float, default=0.1)
parser.add_argument("--timespan", "--ts", "--roi", help="Time span of transient search. This is the region of interest used in estimating FAR, default=20", type=float, default=20.0)
parser.add_argument("--emin", help="Lower energy to be used (keV)", type=float,default = 20)
parser.add_argument("--emax", help="Upper energy to be used (keV)", type=float,default =200)
parser.add_argument("--code_dir",help='Full path to the code directory of fluxlimits codes', type=str, default='/home/czti/CZTI-fast-transients/fluxlimit_codes/')
args = parser.parse_args()

if args.tbin is None:
	tbin = np.array([0.1, 1.0, 10.0])
else:
	tbin = np.array(np.float64(args.tbin))

args.tbin=tbin

#glob all bc_ds_pc files
pc_files = glob.glob("../Neighbouring_Orbit_Files/*.evt*")
pc_files = [path.replace("../Neighbouring_Orbit_Files", "") for path in pc_files]
pc_files.sort()
print(pc_files)

#Create rates dir
if not os.path.exists("rates"):
    os.makedirs("rates")

#Run bkgclean
for i, pc_file in enumerate(pc_files):
	# subp.call(["python %s/bkgclean.py -f %2.3f --plotlc --emin %4.4f --emax %4.4f --timespan %4.2f -b %4.2f -b %4.2f -b %4.2f all_orbits/%s" % (args.code_dir, args.far, args.emin, args.emax, args.timespan, tbin[0], tbin[1], tbin[-1], pc_files[i]) ], shell=True)
    subp.call(f"python {args.code_dir}/bkgclean.py -f {args.far} --plotlc \
		--emin {args.emin} --emax {args.emax} --timespan {args.timespan} \
			-b {tbin[0]} -b {tbin[1]} -b {tbin[2]} ../Neighbouring_Orbit_Files/{pc_file}", shell=True)
	
#Run joint cutoff to get average rates
print("Running Jointcutoff to Calculate Final Rates...")

for tb in tbin:
	bkgclean.jointcutoff(far=args.far, filepattern=f"rates/AS*hist_tbin{tb}.fits", outbase=f"rates/far{args.far}_{tb}",tbin=tb , timespan=args.timespan)
