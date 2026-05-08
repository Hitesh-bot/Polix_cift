from astropy.io import fits
import glob
import os, subprocess
import argparse

parser = argparse.ArgumentParser()
parser.add_argument('Dir', help="Path to level2 directory")
args = parser.parse_args()
efile = open('header_error_files.txt','a')
all_bclivetime = sorted(glob.glob(args.Dir+'/*/czti/orbit/*/modeM0/*bc_livetime.fits'))
for file in all_bclivetime:
	header = fits.open(file)[0].header
	if('LV_BINSIZE' not in header):
		efile.write(file+'\n')
efile.close()
