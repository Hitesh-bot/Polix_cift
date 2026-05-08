#!/usr/bin/env python2.7
import numpy as np
import healpy as hp
import argparse
from astropy.table import Table, Column
from astropy.io import fits
import astropy.units as u
import astropy.coordinates as coo
import astropy.constants as con
from astropy.time import Time


if __name__ == '__main__':
	parser = argparse.ArgumentParser(description='Code used to find massmodel gridpoints given a LIGO localization map')
	parser.add_argument('infile', help="Input baystar fits file")
	parser.add_argument('trigtime', help='Trigger time of the event in UTC eg: 2019-01-01T01:23:45.67')
	parser.add_argument('--nside', help="Resolution of the massmodel grid that dictates the degradation of LIGO map", type=int, default=16)

	args= parser.parse_args()
	filename = args.infile
	mjd_t0 = Time(55197.00, format="mjd")
	trigger_time = Time(args.trigtime)
	czti_time = (trigger_time - mjd_t0).sec

	prob = hp.read_map(filename)
	nside_ligo = hp.get_nside(prob)
	ra_max, dec_max=hp.pix2ang(nside_ligo, np.argmax(prob), lonlat=True)
	nside_mass = args.nside
	scale = hp.nside2npix(nside_ligo)/float(hp.nside2npix(nside_mass))

	prob_degrade = (hp.ud_grade(prob, nside_mass))*scale
	index = np.arange(hp.nside2npix(nside_mass)) + 1

	t=Table()
	Pixel_index = Column(index, name='Pixel_index')
	Probability = Column(prob_degrade, name='Probability')	
	t.add_column(Pixel_index)
	t.add_column(Probability)

	des_sort_prob = np.flip(np.sort(prob_degrade), axis =0)

	cum_sum = np.cumsum(des_sort_prob)

	if abs(cum_sum[-1]-1.0)>0.01:
		print("Error ! Degrading is not done properly. The cumilative sum of probability doesn't add up to 1\n")
		print(cum_sum[-1])

	cut_prob = des_sort_prob[np.argmin(abs(cum_sum - 0.9))]

	t_90 = t[t['Probability']>=cut_prob]
	print("\n")
	print("Timestamp of the event in UTC is : {t}\n".format(t=args.trigtime))
	print("Number of gridpoints in 90% probability region are {l} \n".format(l=len(t_90)))
	print('RA and Dec correponding to maximum probability is {a} and {b}'.format(a= ra_max, b= dec_max))
	print("\n")

	np.savetxt('/home/czti/max_prob.txt', np.array([ra_max, dec_max]), delimiter = ',', fmt='%s')
