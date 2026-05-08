#!/usr/bin/env python2.7

import subprocess, glob2, os, sys
from astropy.io import fits

def check_and_add_header():
	all_bclivetime = sorted(glob2.glob('./*_livetime.fits'))
	for ltfile in all_bclivetime:
		hdul = fits.open(ltfile)
		for i in range(len(hdul)):
			if('LV_BINSIZE' not in hdul[i].header):
				print "Header Keyword Missing in the extension {i} of the file {fil}\n".format(i=i, fil = ltfile)
				hdul[i].header['LV_BINSIZE'] = 1.0
				print "Missing Header Keyword Added\n"
			else:
				print "Header Keyword Already exist in the file {fil}".format(fil = ltfile)
				#hdul.close()
				continue
		hdul.writeto(ltfile,overwrite=True)

check_and_add_header()
'''
processed = open('proc_obsids.txt','r').readlines()
queue = sorted(glob2.glob('data/level2/*'))
flag_proc = False
flag_plot = False
if(queue != []):
	for directory in queue:
		dirname = os.path.basename(directory)
		print dirname
		if(dirname+'\n' in processed):
			print "Obs-ID already processed once, moving on..."
			continue
		check_and_add_header(directory)
		try:
			subprocess.call('python new_scripts/find_grbs.py '+dirname,shell=True)
			print "Processing successful"
			flag_proc = True
		except:
			print "Error in find_grbs.py processing"
		try:
			subprocess.call('python new_scripts/all_plot.py '+dirname,shell=True)
			print "Plotting successful"
			flag_plot = True
		except:
			print "Error in all_plot.py plotting"
		if(flag_proc and flag_plot):
			toproc = open('proc_obsids.txt','a')
			toproc.write(dirname+'\n')
			toproc.close()
'''
