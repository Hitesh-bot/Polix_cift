#!/usr/bin/env python3

from astropy.time import Time
from astropy import units as u
import argparse

if __name__=='__main__':

	parser = argparse.ArgumentParser('Code used to convert utc to czti time and viceversa')
	parser.add_argument("tag", help='Decides whether to convert utc to czti time or vice versa. 0 for former and 1 for later', type=int)
	parser.add_argument("time", help="Time (czti time or utc)", type=str)

	args = parser.parse_args()
	
	ref_t = Time('2010-01-01T00:00:00', format='isot', scale='utc')

	if args.tag==0:
		print("\n Converting UTC to czti time")
		t = Time(args.time, format='isot', scale='utc')
		czt_time = (t - ref_t).sec
		print("\n CZT time corresponding to "+args.time+" is "+str(czt_time))  
	elif args.tag==1:
		print("\n Converting czti time to UTC")
		utc_time = ref_t + float(args.time)*u.second 
		print("\n UTC corresponding to "+args.time+" is "+str(utc_time.isot))  

