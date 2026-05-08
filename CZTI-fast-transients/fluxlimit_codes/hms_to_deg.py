#!/usr/bin/env python3.5

from astropy.coordinates import SkyCoord
from astropy import units as u
import numpy as np
import argparse


if __name__ == '__main__':

	parser =  argparse.ArgumentParser(description="Code used to convert RA, Dec from (hms, dms) to (deg, deg)")
	parser.add_argument('input_values', help='Input values of RA and Dec, format=10:20:30 -5:25:35', type=str)
	
	args=parser.parse_args()

	coo = SkyCoord(args.input_values, unit=(u.hourangle, u.degree))

	print('The tarnsient has RA = {a} in hms and RA = {b} in deg\n'.format(a=args.input_values.split(' ')[0], b=coo.ra))

	print('The tarnsient has Dec = {a} in hms and Dec = {b} in deg'.format(a=args.input_values.split(' ')[-1], b=coo.dec))
