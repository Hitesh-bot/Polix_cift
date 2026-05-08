#!/usr/bin/env python2.7

from astropy.io import fits
import argparse
from matplotlib import pyplot as plt
from astropy.time import Time

if __name__ == '__main__':
	
	parser = argparse.ArgumentParser(description="Snippet used to find if AstroSat is/isn't in SAA")
	parser.add_argument("infile", help='Input fits file (level2 evt or bc_evt or bc_ds_pc.evt', type=str)
	parser.add_argument("time", help="Required UTC eg '2019-01-01 15:00:00' ", type=str)
	parser.add_argument("--save", help="whether to save the histogram of time, 0 if no, 1 if yes", default=0)

	args = parser.parse_args()

	mjd_t0 = Time(55197.00, format="mjd")
	trigtime = Time(args.time)
	czti_time = (trigtime - mjd_t0).sec

	data = fits.getdata(args.infile)

	time = data['TIME']

	plt.plot(time)
	plt.axhline(y=czti_time)

	if args.save == 1:
		plt.savefig("SAA.png")

	plt.show()


