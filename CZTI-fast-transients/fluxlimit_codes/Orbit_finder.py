#!/usr/bin/env python2.7

"""
Used to find the nearest grid point of mass model simulation
to the required point
"""

from astropy.table import Table,Column
import astropy.units as u
import astropy.coordinates as coo
import astropy.constants as const
from astropy.time import Time
import numpy as np
import subprocess as subp
import os,glob

import argparse

parser = argparse.ArgumentParser()
parser.add_argument("orbit",type=str,nargs='+',help='Number tag of the event orbit eg : [15101,15102]')
parser.add_argument("date",type=str,help='Date to match the Observational to find the neighbouring orbits eg : 20180304 since obsid will be of form 20180304_G08_..')

args= parser.parse_args()

event_orbit = args.orbit

date = args.date

req_orbits_before = range(int(event_orbit[0])-1,int(event_orbit[0])-11,-1)
req_orbits_after = range(int(event_orbit[-1])+1,int(event_orbit[-1])+11,1)

filler  ="{:05d}".format
req_orbits_before = map(filler,req_orbits_before)
req_orbits_after  =map(filler,req_orbits_after)

year = date.split('-')[0]
month = date.split('-')[1]
day = date.split('-')[2]

if day=='03' or day=='02' or day=='01':
	mod_month='0'+str(int(month)-1)
	mod_date= np.array(['27','28','29','30','31'])
	mod_date_after = np.array(['01','02','03','04','05'])

	mod_obsid=[]

	for i in mod_date:
		full_date = year+mod_month+i
		mod_obsid.append(full_date)

	for i in mod_date_after:
		full_date = year+month+i
		mod_obsid.append(full_date)
elif day=='29' or day=='30' or day=='31':
        mod_month='0'+str(int(month)+1)
        mod_date= np.array(['27','28','29','30','31'])
        mod_date_after = np.array(['01','02','03','04','05'])

        mod_obsid=[]

        for i in mod_date:
                full_date = year+month+i
                mod_obsid.append(full_date)

        for i in mod_date_after:
                full_date = year+mod_month+i
                mod_obsid.append(full_date)
else:
	full_date=int(year+month+day)
	mod_obsid = range(full_date-5, full_date+5,1)

obsid = mod_obsid


orbits_b=[]

orbits_a=[]

def SLEW_filter(a,b):
	for i in b:
		if i in a:
			a.remove(i)
	return a

f=open('neighbour_orbits_list.txt','w+')

def neighbour_orbits(orbits,obsid,req_orbits):
	if len(orbits)<5:
		for i in obsid:
			all_files=glob.glob("/data2/czti/level2/{i}*".format(i=i))
			slew_files = files=glob.glob("/data2/czti/level2/{i}_SLEW*".format(i=i))
			files = SLEW_filter(all_files,slew_files)
			files.sort()
			for k in files:
				for j in req_orbits:
					if os.path.isdir("{dir}/czti/orbit/{orbit}".format(dir=k,orbit=j))==True:
						if len(orbits)<5:
							orbits.append(os.path.dirname("{dir}/czti/orbit/{orbit}/".format(dir=k,orbit=j)))
							f.write('{dir}/czti/orbit/{orbit}/\n'.format(dir=k,orbit=j))
	return orbits

orbits_before = neighbour_orbits(orbits_b,obsid,req_orbits_before)
orbits_after = neighbour_orbits(orbits_a,obsid,req_orbits_after)
print(orbits_before,orbits_after)
