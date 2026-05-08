#!/usr/bin/env python2.7

"""
	Fit a time-dependent background to CZTI data and subtract it or replace it
	with a constant. Correctly account for fractional bins.
	Ask user for binning size

	$Date: 2016-05-18 11:37:27 +0530 (Wed, 18 May 2016) $
	$Rev: 1086 $
"""

from astropy.io import fits
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import argparse, os, glob, sys
from scipy.signal import savgol_filter, medfilt
from astropy.table import Table, Column
from matplotlib.backends.backend_pdf import PdfPages

countsbin = 1.0 # Size of the bins of count rate histogram
colors = ['r', 'g', 'b', 'c']

#------------------------------------------------------------------------
# Functions
def makeparser():
	parser = argparse.ArgumentParser(epilog="""

		Filter the data by subtracting a polynomial of order `order` over
		data spanning `filterwidth` time. Then calculate a cutoff rate such
		that the false alarm rate is `far` for a time span of length
		`timespan` (for region of interest).

		For instance, if timespan=100 and far=0.1, then the cutoff is
		decided such that there is at most 1 false positive in a 1000 sec
		interval.

		Version  : $Rev: 1086 $
		Last Update: $Date: 2016-05-18 11:37:27 +0530 (Wed, 18 May 2016) $

	""")
	parser.add_argument("infile", help="Event file to be used for processing", type=str)
	parser.add_argument("outbase", nargs="?", default=None, type=str, help="Stem to be prepended to all output files.")
	parser.add_argument("--noplothist", dest='plothist', action='store_false') # If option not given, args.plothist becomes True
	parser.add_argument("--nosavehist", dest='savehist', action='store_false') # If option not given, args.savehist becomes True
	parser.add_argument("--plotlc", dest='plotlc', action='store_true') # If option not given, args.plotlc becomes False
	parser.add_argument("--savelc", dest='savelc', action='store_true') # If option not given, args.savelc becomes False
	#parser.add_argument("-c", "--confidence", help="Confidence level from 0 to 1. Default = 0.99 (99%)", type=float, default=0.99)
	parser.add_argument("-f", "--far", help="False alarm rate for individual quadrant, from 0 to 1. Default=0.1", type=float, default=0.1)
	parser.add_argument("--timespan", "--ts", "--roi", help="Time span of transient search. This is the region of interest used in estimating FAR, default=1000.0", type=float, default=1000.0)
	parser.add_argument("-o", "--filter_order", "--order", help="Polynomial order for SG filter, default=2", type=int, default=2)
	parser.add_argument("-w", "--filterwidth", help="Number of seconds to use for SG filtering, default=100", type=float, default=100.0)
	parser.add_argument("-b", "--tbin", help="Bin sizes for output lightcurve. Default = [0.1, 1.0, 10.0]", action="append")
	parser.add_argument("--tmin", default=0.0, type=float, help="Start time for lightcurve (CZTI seconds)")
	parser.add_argument("--tmax", default=1e15, type=float, help="End time for lightcurve (CZTI seconds)")
	parser.add_argument("--emin", help="Lower energy to be used (keV)", type=float) # set LOW default
	parser.add_argument("--emax", help="Upper energy to be used (keV)", type=float) # set LOW default
	parser.add_argument("--ebin", help="Energy bin size (keV). Default = 10 keV", type=float, default=10) # set LOW default
	parser.add_argument("-t", "--threshold", help="Threshold count rate for finding contiguous windows", type=float, default=0.0)
	parser.add_argument("-r", "--rate", help="Typical rate (counts/sec), used to calculate upper bound for histograms. Needs to be tweaked if the program gives an Error", type=float, default=120.0)
	parser.add_argument("-q", "--quiet", help="Give verbose on-screen output", action='store_true') # defaults to false
	parser.add_argument("--tclip", default=5.0, type=float, help="Time in seconds to be clipped at the begining and at the end of window after detrending")
	return parser

def get_odd_bins(interval, binsize):
	"""
	Return an integer odd number of bins, such that they span 'interval'
	"""
	num_bins = np.ceil(1.0 * interval / binsize).astype(int)
	if (num_bins % 2) == 0:
		num_bins -= 1
	return num_bins

def energy_limits(hdu,args):
	emin = 2000 ; emax = 0 ;erange=[]
	for quad in range(4):
		if len(hdu[quad+1].data) > 0:
			new_min = min(hdu[quad+1].data['energy'])
			emin = min([emin, new_min])
			new_max = max(hdu[quad+1].data['energy'])
			emax = max([emax, new_max])
	if (args.emin is None):
		erange.append(emin)
			
	else:
		erange.append(args.emin)
			
	if (args.emax is None):
		erange.append(emax)
			
	else:
		erange.append(args.emax)
	
	return erange


def get_energy_bins(input_data,quad,emin,emax):
	""" 
	Returns the data afer filtering for energy range provided
	"""
	hdu = fits.open(args.infile)
	energies = hdu[quad+1].data['energy']
	filters=np.sort(np.append(np.where(energies>emax)[0],np.where(energies<emin)[0]))
	data_new=np.delete(input_data,filters)
	return data_new


def cleaner(args):
	"""
	The main function which does all the computing
	
	"""
	#time buffer. t_buff seconds will be removed from start and end of each window after detrending.
	#------------------------------------------------------------------------
	
	# Parse arguments 
	if args.outbase is None:
		args.outbase = os.path.basename(args.infile)
		args.outbase = "rates/" + args.outbase[:args.outbase.rfind(".")] # Remove extension
		if not args.quiet: print("Setting outbase name as ", args.outbase)
		

	# Default set of bins = [0.01, 0.1, 1.]
	if args.tbin is None:
		tbins = np.array([0.1, 1.0, 10.0])
	else:
		tbins = np.array(np.float64(args.tbin))
	args.tbin = tbins
	if not args.quiet: print("Lightcurve bin sizes: ", tbins)

	if max(tbins) > args.filterwidth:
		print("   ERROR:")
		print("   Bin size cannot be larger than filter length !")
		raise SystemExit

	#------------------------------------------------------------------------
	# Find tmin and tmax

	hdu = fits.open(args.infile)

	if not args.quiet: print("Determining tmin and tmax from data")
	tmin = 1e15
	tmax = 1
	for quad in range(4):
		if len(hdu[quad+1].data) > 0:
			newmin = min(hdu[quad+1].data['Time'])
			tmin = min([tmin, newmin])
			newmax = max(hdu[quad+1].data['Time'])
			tmax = max([tmax, newmax])

	# Override from command line inputs
	# new tmin is HIGHER of data and user spec
	# new tmax is LOWER of data and user spec
	tmin = max([tmin, args.tmin])
	tmax = min([tmax, args.tmax])

	args.tmin = tmin
	args.tmax = tmax
	num_times = int(np.ceil(tmax - tmin))

	#------------------------------------------------------------------------
	# Find contiguous data windows, quadrant-wise
	# make 1-sec bins, find non-zero ones. For typical rates of 90-100
	# counts per second, the probability of having 0 counts by chance is
	# 10^-40 or lower!

	# Initialize arrays
	timestamps_1s = np.arange(tmin, tmax+1)
	lightcurves = np.zeros([4, num_times])
	lc_mask=np.ones(num_times, dtype=bool)

	# Calculate histogram limits
	rate_high = args.rate * tbins * 3 + 20
	rate_low = - args.rate * tbins * 2 - 10

	all_rates = []   # all_rates[c_bin] is an array of rates (X axis)
	all_counts = []  # all_counts[quad, c_bin] is an array of counts (Y axis)
	all_times = []   # all_times[quad, c_bin] is an array of timestamps (X axis)
	all_lc = []	  # all_lc[quad, c_bin] is an array of counts in that timestamp (Y axis)
	all_windows = []
	for c_bin, tbin in enumerate(tbins):
		all_rates.append(np.arange(rate_low[c_bin], rate_high[c_bin], countsbin))
	for quad in range(4):
		quad_counts = []
		quad_times = []
		quad_lc = []
		for c_bin, tbin in enumerate(tbins):
			quad_counts.append(np.zeros(np.floor(1.0*(rate_high[c_bin] - rate_low[c_bin])/countsbin -1).astype(int) ))
			quad_times.append([])
			quad_lc.append([])
		all_counts.append(quad_counts)
		all_times.append(quad_times)
		all_lc.append(quad_lc)

	#for quad in range(4):
	for quad in range(4):
		quad_windows = []
		if len(hdu[quad+1].data) > 0:
			evt_times = hdu[quad+1].data['Time']
			energy_range = energy_limits(hdu,args)
			emin= energy_range[0];emax= energy_range[1]
			evttimes = get_energy_bins(evt_times,quad,emin,emax)
			lc = np.histogram(evttimes, bins=timestamps_1s)
			lightcurves[quad, :] = lc[0]
			lc_mask = lc[0] > args.threshold

			# Find windows
			loc_change = np.where(lc_mask[1:] != lc_mask[:-1])
			t_change = timestamps_1s[loc_change[0]].tolist()

			# If lc_mask[0] is True, first window is from tmin to t_change[0]
			# Else first window is from t_change[0] to t_change[1]
			if lc_mask[0] == True:
				t_change.insert(0, tmin)
			# Now if number of changes is odd, then add tmax at the end
			if (len(t_change) % 2) == 1:
				t_change.append(tmax)

			num_win = len(t_change)/2
			# Now work on each window
			if not args.quiet: print("Found {num_win} windows for quadrant {quad} - ".format(num_win=num_win, quad=['A', 'B', 'C', 'D'][quad]))
			for c_win in range(int(num_win)):
				win_start = t_change[c_win * 2] 
				win_end = t_change[c_win * 2 + 1]
				# These times are lower and upper bounds
				# Now use searchsorted to find all events in this range
				bounds = evttimes.searchsorted([win_start, win_end])	
				win_times = evttimes[bounds[0]:bounds[1]]
				try:
					win_start = win_times[0] 
					win_end = win_times[-1] 
				except IndexError:
					continue
				quad_windows.extend([win_start, win_end])
				if not args.quiet: print(win_start, win_end)
				for c_bin, tbin in enumerate(tbins):
					if win_end - win_start < tbin: continue
					if win_end - win_start < args.filterwidth: continue
					win_lc, times = np.histogram(win_times, bins=np.arange(win_start , win_end , tbin)) # purposely not win_end + tbin
					if max(win_lc) >= rate_high[c_bin]:
						print(" *** Error: found surprisingly high rate! *** ")
						print("Bin size: ", tbin)
						print("Expected maximum: ", rate_high[c_bin])
						print("Obtained value: ", max(win_lc))
						print("Window from", win_start, "to", win_end)
						print("Quadrant ", ['A', 'B', 'C', 'D'][quad])
						# plt.plot(bins[:-1], win_lc)
					# Now filter this data to detrend it
					filt_bins = get_odd_bins(args.filterwidth, tbin)
					win_filt = savgol_filter(win_lc, filt_bins, args.filter_order)
					#win_filt = medfilt(win_lc, int(filt_bins))
					clean_lc = win_lc - win_filt
					# clean_lc is the count rate. we want a histogram of that
					tsout = 0.5 * (times[1:] + times[:-1])
					good = np.where(np.logical_and(tsout>tsout[0]+args.tclip, tsout<tsout[-1]-args.tclip))
					tsout = tsout[good]
					clean_lc=clean_lc[good]	
					all_times[quad][c_bin].extend(np.copy(tsout))
					all_lc[quad][c_bin].extend(np.copy(clean_lc))
					rate_counts, rate_bins = np.histogram(clean_lc, bins=np.arange(rate_low[c_bin], rate_high[c_bin], countsbin))
					all_counts[quad][c_bin] += rate_counts
			all_windows.append(quad_windows)
			print
		else:
			print("Quadrant {quad} has no data".format(quad = ['A', 'B', 'C', 'D'][quad]))
			all_windows.append(np.zeros[0])
	return args, all_rates, all_counts, all_windows, all_times, all_lc

def cutoffrate(args, all_rates, all_counts):
	#------------------------------------------------------------------------
	# Calculate the cutoff rates for a given False Alarm Rate
	# Plot the histograms and write output files

	cutoff_rates = np.zeros((4, len(args.tbin)))

	for c_bin, tbin in enumerate(args.tbin):
		# Calculate the desired confidence interval
		# number of bins in roi: n_bin = timespan/tbin
		# Number of bins in which 1 false alarm is acceptable: tot_bin = n_bin/far
		# Hence, confidence is 1 in tot_bin, i.e 1/(n_bin/far) = 1/(timespan/tbin/far)
		confidence = 1.0 - tbin * args.far / args.timespan
		plt.figure()
		print("\n{tbin} second binning".format(tbin=tbin))
		this_rate = 0.5 * (all_rates[c_bin][1:] + all_rates[c_bin][:-1])
		if args.savehist:
			tab = Table((all_rates[c_bin][1:], all_rates[c_bin][:-1]), names=["rstart", "rend"])
			comments = ["Created from {infile}".format(infile=args.infile), 
					"Transient search timespan = {timespan} sec".format(timespan=args.timespan),
					"Bin size = {tbin} sec".format(tbin=tbin),
					"False alarm rate = {far}".format(far=args.far),
					"SG filter order = {order}".format(order=args.filter_order),
					"SG filter width = {filterwidth} sec".format(filterwidth=args.filterwidth),
					"Data time range: {tmin} to {tmax}".format(tmin=args.tmin, tmax=args.tmax)]
		for quad in range(4):
			quadname = ['A', 'B', 'C', 'D'][quad]
			cum_frac = 1.0 * np.cumsum(all_counts[quad][c_bin]) / np.sum(all_counts[quad][c_bin])
			# Find the index corresponding to the confidence level desired
			cutoff_index = np.searchsorted(cum_frac, confidence)
			cutoff_fracindex = np.interp(confidence, cum_frac[cutoff_index-1:cutoff_index+1], [cutoff_index-1, cutoff_index])
			# Convert the index to a rate
			confidence_rate = np.interp(cutoff_fracindex, [cutoff_index-1, cutoff_index], this_rate[cutoff_index-1:cutoff_index+1])
			cutoff_rates[quad, c_bin] = confidence_rate
			if args.savehist:
				col = Column(name=quadname, data=all_counts[quad][c_bin], dtype=np.int64)
				tab.add_column(col)
				tab.meta["RATE_"+quadname] = confidence_rate
			if args.plothist:
				label = "{quad}: {conf:0.2f}".format(quad=quadname, conf=confidence_rate)
				plt.plot(this_rate, all_counts[quad][c_bin], label=label, c=colors[quad])
				plt.axvline(confidence_rate, ls='dashed', c=colors[quad])
			if not args.quiet: print("Quadrant {quad} cutoff: {confrate:0.2f}".format(quad=quadname, confrate=confidence_rate))
		# End loop over quads
		if args.savehist:
			filename = "{stem}_hist_tbin{tbin}.fits".format(stem=args.outbase, tbin=tbin)
			tab.meta['comments'] = comments
			tab.write(filename, format="fits", overwrite=True)
		if args.plothist:
			plt.legend()
			plt.title("{tbin} second binning. FAR {far}, cutoff:{conf:0.4f}%".format(tbin=tbin, far=args.far, conf=confidence*100.0))
			plt.suptitle(os.path.basename(args.infile))
			plotfile = "{stem}_tbin{tbin}.pdf".format(stem=args.outbase, tbin=tbin)
			plt.savefig(plotfile)
	# End loop over args.tbin
	return cutoff_rates

def lightcurve(args, all_windows, cutoff_rates, all_times, all_lc):
	"""
	Create lightcurve data files at different resolutions
	"""
	hdu = fits.open(args.infile)
	stat_fname = '{stem}_stats.txt'.format(stem=args.outbase)
	f  = open(stat_fname, 'w')
	f.write("quad : tbin : cutoff_rates : stat : counts \n")
	for c_bin, tbin in enumerate(args.tbin):
		if not args.quiet: print("Creating lightcurves for tbin={tbin}".format(tbin=tbin))
		plotfilename = "{stem}_lc_tbin{tbin}.pdf".format(stem=args.outbase, tbin=tbin)
		if args.plotlc: plotfile = PdfPages(plotfilename)
		for quad in range(4):
			quadname = ['A', 'B', 'C', 'D'][quad]
			stat = sum(i>cutoff_rates[quad, c_bin] for i in all_lc[quad][c_bin])
			f.write(f'{quad} : {tbin} : {cutoff_rates[quad, c_bin]} : {stat} : {len(all_lc[quad][c_bin])} \n')
			if args.savelc:
				filename = "{stem}_lc_tbin{tbin}_{quad}.fits".format(stem=args.outbase, tbin=tbin, quad=quadname)
				lctab = Table((all_times[quad][c_bin], all_lc[quad][c_bin]), names=("time", "counts"))
				comments = ["Created from {infile}".format(infile=args.infile), 
						"Bin size = {tbin} sec".format(tbin=tbin),
						"SG filter order = {order}".format(order=args.filter_order),
						"SG filter width = {filterwidth} sec".format(filterwidth=args.filterwidth),
						"Data time range: {tmin} to {tmax}".format(tmin=args.tmin, tmax=args.tmax)]
				comments.append("Quadrant {quad} windows: {win}".format(quad=quadname, win=",".join(map(str, all_windows[quad])) ))
				lctab.meta['comments'] = comments
				lctab.write(filename, format="fits")
				if not args.quiet: print("Lightcurves saved to", filename)
			if args.plotlc:
				# Make plot for each quadrant
				plt.clf()
				plt.plot(all_times[quad][c_bin], all_lc[quad][c_bin], color=colors[quad])
				plt.title("Quadrant {quad}: {tbin} second binning.".format(tbin=tbin, quad=quadname))
				plt.xlabel("Time(sec)")
				plt.ylabel("Counts/sec")
				for x in all_windows[quad]: plt.axvline(x, color='gray', linestyle='dashed')
				plt.axhline(cutoff_rates[quad, c_bin], color='black', linestyle='dotted')
				plotfile.savefig()
		f.write("\n")
		# End quadrant for loop
		if args.plotlc:
			plotfile.close()
	f.close()

def addhist(args, filepattern, outbase, plot=True):
	"""
	Function to be used by importing this code.
	Combine various histograms and give total cutoff level
	"""
	plotfile = PdfPages(outbase+"_allhist.pdf")

	figA = plt.figure(0)
	plt.clf()   # Just in case it was active before
	figB = plt.figure(1)
	plt.clf()   # Just in case it was active before
	figC = plt.figure(2)
	plt.clf()   # Just in case it was active before
	figD = plt.figure(3)
	plt.clf()   # Just in case it was active before

	filelist = glob.glob(filepattern)
	num_files = len(filelist)
	if num_files < 2:
		print(" *** ERROR *** ")
		print(" Pattern must match at least two files!")
		raise SystemExit

	# First file
	data = fits.getdata(filelist[0], 1)
	alldata = np.zeros((4, len(data)), dtype=float)
	for quad, quadname in enumerate(['A', 'B', 'C', 'D']):
		alldata[quad,:] = np.copy(data[quadname])
		plt.figure(quad)
		plt.title("Quadrant {quad}".format(quad=quadname))
		plt.xlabel("Rate (counts/sec)")
		plt.ylabel("Frequency")
		x = 0.5 * (data['rstart'] + data['rend'])
		plt.plot(x, data[quadname]/float(data[quadname].max()), color='gray', alpha=0.3, label="Individual orbits")

	# Other files
	for filename in filelist[1:]:
		datanew = fits.getdata(filename, 1)
		if np.any(data['rstart'] != datanew['rstart']) or np.any(data['rend'] != datanew['rend']):
			print(" *** Error *** ")
			print(" Rates columns in the following files don't match:")
			print(filelist[0])
			print(filename)
			raise SystemExit
		for quad, quadname in enumerate(['A', 'B', 'C', 'D']):
			plt.figure(quad)
			x = 0.5 * (datanew['rstart'] + datanew['rend'])
			plt.plot(x, datanew[quadname]/float(datanew[quadname].max()), color='gray', alpha=0.3)
			alldata[quad] += datanew[quadname]
	# Plot final histogram
	all_counts = []
	for quad, quadname in enumerate(['A', 'B', 'C', 'D']):
		plt.figure(quad)
		x = 0.5 * (data['rstart'] + data['rend'])
		plt.plot(x, (alldata[quad]*1.0/num_files) / (alldata[quad].max()*1.0/num_files), label="Average of ten orbits")
		all_counts.append([alldata[quad]])
	# Now calculate cutoffs
	all_rates = [np.copy( np.concatenate((data['rend'], [data['rstart'][-1]])) )]
	cutoff_rates = cutoffrate(args, all_rates, all_counts)
	print("Cutoff rates are: ", cutoff_rates)
	for quad, quadname in enumerate(['A', 'B', 'C', 'D']):
		plt.figure(quad)
		plt.axvline(cutoff_rates[quad], label="Cutoff: {rate} cnts/sec".format(rate=cutoff_rates[quad]))
		plt.legend()
		plotfile.savefig()
	plotfile.close()


def jointcutoff(filepattern, tbin, outbase, far,timespan):
	"""
	This is the code to be run instead of main, for combining histograms and calculating joint cutoff rates
	"""
	parser = makeparser()
	args = parser.parse_args([filepattern, outbase])
	args.tbin = np.array([tbin])
	args.plothist = False
	args.timespan = timespan
	args.far = far
	addhist(args, filepattern, outbase)



#------------------------------------------------------------------------
# Main code for standalone running:
if __name__ == '__main__':
	parser = makeparser()
	args = parser.parse_args()
	#sys.stdout = open('bkg_clean_log.txt', 'w+')
	# Calculate cleaned histograms. Nothing written to disk!
	args, all_rates, all_counts, all_windows, all_times, all_lc = cleaner(args)
	print(args)
	# Calculate cutoff rates, write histograms to disk
	cutoff_rates = cutoffrate(args, all_rates, all_counts)
	print("Cutoff rates are: ", cutoff_rates)
	if (args.plotlc or args.savelc): lightcurve(args, all_windows, cutoff_rates, all_times, all_lc)
	print("""
	You may want to combine and analyse histograms as follows:
	import bkgclean
	bkgclean.jointcutoff("rates/AS*hist_tbin10.0.fits", 10.0, "rates/far0.3")

	MAKE SURE that there are no other hist*fits files in rates!
	""")
