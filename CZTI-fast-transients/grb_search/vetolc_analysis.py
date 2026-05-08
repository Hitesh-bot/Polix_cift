from astropy.io import fits
import numpy as np
import argparse, glob, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages


def parse():
	parser = argparse.ArgumentParser()
	parser.add_argument('directories', help="Runs on which analysis needs to. Select from the given list. Default is none"
						, nargs='+',type=str)
	parser.add_argument("-b", "--tbin", help="Bin sizes for output lc. Default = [0.1, 1.0, 10.0]", action="append",
						type=float, default = [1.0,10.0])
	#parser.add_argument('-pf','--plotflag', action='store_true')
	args = parser.parse_args()
	#args.plotflag = True
	direcs = []
	for i in range(len(args.directories)):
		args.directories[i] = sorted(glob.glob('data/local_level2/'+args.directories[i]))
		direcs = direcs + args.directories[i]
	for c_dir in range(len(direcs)):
		if(direcs[c_dir][-1] != '/'):
			direcs[c_dir] = direcs[c_dir] + '/'
	args.directories = direcs
	return args

args = parse()
for dirpath in args.directories:
	dirname = os.path.basename(os.path.dirname(dirpath))
	orbits = sorted(glob.glob(dirpath+'czti/orbit/*'))
	for tb in args.tbin:
		print(tb)
		pdffile = PdfPages(dirname+'_'+str(tb)+'.pdf')
		for orbit in orbits:
			print(os.path.basename(orbit))
			dtlcs0 = sorted(glob.glob(orbit+'/*veto_'+str(tb)+'_0*'))
			dtlcs1 = sorted(glob.glob(orbit+'/*veto_'+str(tb)+'_1*'))
			for q,lcf in enumerate(dtlcs0):
				hdu0 = fits.getdata(lcf)
				hdu1 = fits.getdata(dtlcs1[q])
				time = hdu0['time']
				lc_detrend = hdu0['vetocounts'] + hdu1['vetocounts']
				mask = hdu0['vetomask']*hdu1['vetomask']
				lc = hdu0['orig_vetocts'] + hdu1['orig_vetocts']
				trend = hdu0['trend'] + hdu1['trend']
				plt.figure()
				plt.plot(time[~mask],lc_detrend[~mask],'r',label='Detrended')
				plt.plot(time[~mask],lc[~mask],'b',label='Original')
				plt.plot(time[~mask],trend[~mask],'-g',label='Trend')
				plt.legend()
				plt.xlabel('Time')
				plt.ylabel('Veto counts')
				plt.title(os.path.basename(orbit) +' Quad '+ str(q))
				pdffile.savefig()
				plt.close()
		pdffile.close()
