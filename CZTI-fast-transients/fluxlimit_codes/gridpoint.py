#!/usr/bin/env python2.7

"""

"""

from astropy.table import Table,Column
import astropy.units as u
from astropy.coordinates import SkyCoord
import astropy.coordinates as coo
import astropy.constants as const
from astropy.time import Time
import numpy as np
import subprocess as subp
import os,glob
import argparse



def grid_point(req_theta, req_phi):

	theta_li = np.array(Table.read('/mnt/nas2_czti/massmodelgrid/final_theta.txt',format='ascii')['theta'])
	phi_li = np.array(Table.read('/mnt/nas2_czti/massmodelgrid/final_phi.txt',format='ascii')['phi'])
	err_theta = abs(theta_li -req_theta)
	err_phi	= abs(phi_li - req_phi)
	tot_error = err_phi + err_theta

	index = np.argmin(tot_error)

	th = '{:06.2f}'.format(theta_li[index])
	ph = '{:06.2f}'.format(phi_li[index])

	name = 'T'+th+'_P'+ph

	return th,ph,name


if __name__ == '__main__':

	parser = argparse.ArgumentParser(description='snippet used to find closest theta phi on mm grid')
	parser.add_argument('--th', help='theta of the burst', type=float)
	parser.add_argument('--ph', help='phi of the burst', type=float)

	args = parser.parse_args()
	

	print ("-----------------------------------------------------------")
	print ("Finding the nearest grid point to the transient")
	print ("-----------------------------------------------------------")

	if args.th is None:
		tab = Table.read('./table_angles.txt',format='ascii')
		req_theta = tab['Theta'][0]
		req_phi = tab['Phi'][0]
	else:
		req_theta = args.th
		req_phi = args.ph


	grid_theta,grid_phi,filename = grid_point(req_theta, req_phi)

	print ("-----------------------------------------------------------")
	print ("he nearest grid point is {name}".format(name=filename))
	print ("-----------------------------------------------------------")









	






















