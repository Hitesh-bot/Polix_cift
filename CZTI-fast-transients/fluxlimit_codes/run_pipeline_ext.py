#!/usr/bin/env python2.7

import glob, os, subprocess as subp

#glob necessary files
bc_files = glob.glob('*bc.evt')
bc_files.sort()

mkf_files = glob.glob('*2.mkf')
mkf_files.sort()

livetime_files = glob.glob('*bc_livetime.fits')
livetime_files.sort()

#Create output file names
gti_files = [filename.replace('.mkf', '.gti') for filename in mkf_files]
datasel_files = [filename.replace('bc', 'bc_ds') for filename in bc_files]
pixclean_files = [filename.replace('bc', 'bc_ds_pc') for filename in bc_files]
clean_evt_files = [filename.replace('bc', 'quad_clean') for filename in bc_files]
livetime = [filename.replace('bc.evt', 'livetime.fits') for filename in bc_files]
badpix = [filename.replace('bc.evt', 'badpix.fits') for filename in bc_files]

#Run pipeline
for i in range(len(bc_files)):
	subp.call(["cztgtigen history='n' eventfile=%s mkffile=%s thresholdfile=/home/czti/fluxlimits_codes/mkfThresholds.txt outfile=%s usergtifile='-' " % (bc_files[i], mkf_files[i], gti_files[i])], shell = True)
	subp.call(["cztdatasel infile=%s gtifile=%s gtitype='QUAD' outfile=%s clobber='y' history='n' " % (bc_files[i], gti_files[i], datasel_files[i])], shell = True)
	subp.call(["cztpixclean par_infile=%s par_inlivetimefile=%s  par_outfile1=%s par_writedblevt=n par_outlivetimefile=%s par_badpixfile=%s par_nsigma=5 par_det_tbinsize=1 par_pix_tbinsize=1 par_det_count_thresh=2000 par_pix_count_thresh=200" %(datasel_files[i], livetime_files[i], pixclean_files[i], livetime[i], badpix[i])], shell = True)
	subp.call(["cztevtclean infile=%s outfile=%s alphaval=0 vetorange=0-0 clobber='y' history='n'"%(pixclean_files[i], clean_evt_files[i])], shell=True)
	subp.call(["rm %s %s %s %s" %(gti_files[i], datasel_files[i], livetime[i] , badpix[i])], shell = True)
'''
#Move files to one folder
if not os.path.isdir("all_orbits"):
	os.mkdir("all_orbits")
subp.call(["mv *bc_ds_pc.evt all_orbits"], shell=True)'''
