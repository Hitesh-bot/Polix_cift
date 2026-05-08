#!/home/czti/miniconda3/bin/python3
# Original hash bang from testing stage. Delete this at some point. But keeping cause I want to
#/home/vedant/ligoenv/bin/python3

#########################################################################################
## Script to make LIGO localisation map from the bayestar file and the level2.mkf file to    
## show the Earth Occultation and AstroSat pointing at the time of the LIGO Superevent
#
# Log :
# 2019-11-12: First Version of code (@ved.shenoy)
#			  Uses a diverging colormap where the Earth has a negative probability to have different color. 
# 2019-11-14: Changed the code to have a contour of the Earth's surface instead of using negative probability and a diverging colormap. The old version is commented out at the end of the script. (@ved.shenoy)
#			  The new colormap uses Cylon.
#			  Imported part of the script used in All_angles.py to calculate the angular size of the Earth. 
#			  Trigger time is now an optional argument, and the default value is the value from the bayestar-file header. 
# 2019-11-15: Added an optional argument to make a circle around the maximum probability region
# 2019-12-07: Added 90% and 50% contours to the skymap
#			  Uses filled contours for Earth
#			  Now also shows AstroSat pointing
#			  Show transient is now False by default, since the contours already do the job.
# 2019-12-08: Made input files optional arguments.
# 2019-12-08: Moved code from vedant@kottayam to czti@varunb. (@ved.shenoy)
# 2020-02-12: Made lines showing angle from pointing, currently hard-coded to [70,90,110]


# Imports 
# Standard imports
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D # To make a custom legend. 
from matplotlib.backends.backend_pdf import PdfPages # PDF Backend
 
# Imports to handle HealPIX and make Skymaps
import healpy as hp 
import ligo.skymap.plot # Use the mollweide projection without resorting to too much matplotlib manipulation. 

# Imports to handle the fits files and coordinates
from astropy.io import fits 
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time
import astropy.constants as con
import glob

# Argument Parser
import argparse


def utc2astrosat(utc_time):
	'''
	Function converts UTC to AstroSat time. Is required later to find the coordinates of the Earth from the mkf_file. 
	'''
	mjd_t0 = Time(55197.00, format="mjd") # This is 2010-01-01 00:00:00. The 'reference' time for AstroSat times
	trigtime = Time(utc_time) 
	czti_time = (trigtime - mjd_t0).sec
	return czti_time # AstroSat time is measured in seconds elapsed since 2010-01-01 00:00:00


def make_disc_from_coords(ra, dec, radius):
	'''
	Function to make a disc in the skymap plot
	'''
	# Defining a vector to point at the coordinates. The weird additions are because of the definition of the angles. 
	vec = hp.ang2vec(np.pi/2-np.deg2rad(dec), np.deg2rad(ra))
	# Defining the pixels where the disc is
	disc = hp.query_disc(nside=nside, vec = vec, radius=radius)
	# Making an array for storing the disc
	new_skymap = np.zeros(npix)
	# This will define the new skymap
	new_skymap[disc]= 1
	return new_skymap

def make_contours(skymap, cum_limit):
	'''
	Function to return skymaps to make contours of cumulative sums of probabilities
	'''
	sort_ind = skymap.argsort()
	limit = np.where(np.cumsum(skymap[sort_ind])>=1-cum_limit)[0][0]
	contour = np.zeros_like(skymap)
	contour[sort_ind[:limit]] = 1
	return contour

def pos2earth_radec(mkf_data, trig_time):
	'''
	Given the mkf data and the trigger time (in UTC), return the positions and angular size of the Earth
	This code is lifted off All_angles.py
	'''
	 
	sel = np.where(mkf_data['Time']==int(utc2astrosat(trig_time)))

	earthx = mkf_data['posx'][sel]*u.km
	earthy = mkf_data['posy'][sel]*u.km
	earthz = mkf_data['posz'][sel]*u.km

	earth_czti_distance = np.linalg.norm([earthx,earthy,earthz])*u.km
	earth_angular_size = np.arcsin(con.R_earth/earth_czti_distance).value # this quantity is called earth_occult_angle in All_angles.py 

	earth = SkyCoord(-earthx, -earthy, -earthz, frame='icrs', representation_type='cartesian')
	ra_earth, dec_earth = earth.fk5.ra.value[0], earth.fk5.dec.value[0]

	return ra_earth, dec_earth, earth_angular_size

def roll2czti_radec(mkf_data, trig_time):
	'''
	Given the mkf data and the trigger time (in UTC), return the coordinates of AstroSat's pointing
	This code is lifted off All_angles.py
	'''
	sel = np.where(mkf_data['Time']==int(utc2astrosat(trig_time)))
	roll = SkyCoord( np.median(mkf_data['roll_ra'][sel]) * u.deg, np.median(mkf_data['roll_dec'][sel]) * u.deg )
	ra_czti, dec_czti = roll.ra.value, roll.dec.value

	return ra_czti, dec_czti

# ------------------------------------------------------------------------------------------------
# Main Script
# ------------------------------------------------------------------------------------------------
parser = argparse.ArgumentParser(description='Script to make localization sky map using bayestar file, showing Earth Occultation using the level2.mkf file.')
parser.add_argument('name', help='Name of the transient', type=str)
parser.add_argument('--bayestar_file', default='0',help='full path to the bayestar file, by default /home/czti/bayestar_files/bayestar_[name].fits.gz', type=str)
parser.add_argument('--mkf_file', default='0',help='full path to the mkf file, by default /home/czti/FRB_X_ray_analysis/[name]/Event_files/*.mkf', type=str)
parser.add_argument('--trig_time', help='Trigger time in UTC. Typically of form 2019-07-27T05:30:00. @ved.shenoy turned 20 that day!', default='0', type=str)
parser.add_argument('--output_file', help='Name of output pdf file, by default /home/czti/FRB_X_ray_analysis/S191205ah/Event_files/all_orbits/[name]_skymap', default='0', type=str)
parser.add_argument('--show_transient', help='Plot a 5 degree disc around the maximum probability region', default=False, type=bool)
args = parser.parse_args()

# Defining the inputs. 
name = args.name
bayestar_file = args.bayestar_file
mkf_file = args.mkf_file
trig_time = args.trig_time
output_file = args.output_file

if bayestar_file=='0':
	bayestar_file=glob.glob('/home/czti/bayestar_files/bayestar_{}.fits.gz'.format(name))[0]

if mkf_file=='0':
	mkf_file=glob.glob('/home/czti/FRB_X_ray_analysis/{}/Event_files/*.mkf'.format(name))[0]

if output_file=='0':
	output_file='/home/czti/FRB_X_ray_analysis/{}/Event_files/all_orbits/{}_skymap'.format(name, name)



# Defining the trigtime from the bayestar file
if trig_time=='0':
	utc_trigger = fits.getheader(bayestar_file,1)['DATE-OBS']
	date, time = utc_trigger.split('T')
	utc_time = '{} {}'.format(date, time[:8])
	trig_time = fits.getheader(bayestar_file,1)['DATE-OBS']
else:
	date, time = trig_time.split('T')
	utc_time = '{} {}'.format(date, time[:8])


# Making the plotfile to plot the final localization maps
plotfile = PdfPages('{}.pdf'.format(output_file))

# Read the bayestar file. It is a healpix map, usually with nside=256, but have been cases otherwise.
ligo_skymap = hp.read_map(bayestar_file)
npix = ligo_skymap.size
nside = hp.npix2nside(npix) 


# Read the mkf file
mkf_data = fits.open(mkf_file)[1].data 

# Define the Earth in HealPIX
ra_earth, dec_earth, earth_angular_size = pos2earth_radec(mkf_data=mkf_data, trig_time=trig_time)
earth_skymap = make_disc_from_coords(ra=ra_earth, dec=dec_earth, radius=earth_angular_size)


# Now we define a disc around the maximum probability pixel, just to show where it is in relation to the Earth.
if args.show_transient==True:
	max_prob_pixel = np.argmax(ligo_skymap)
	trans_vec = hp.pix2vec(nside=nside, ipix=max_prob_pixel)
	trans_disc = hp.query_disc(nside=nside, vec=trans_vec, radius=np.deg2rad(3)) 
	trans_skymap = np.zeros_like(ligo_skymap)
	trans_skymap[trans_disc] = 1

# Defining a disc to show AstroSat pointing
ra_czti, dec_czti = roll2czti_radec(mkf_data=mkf_data, trig_time=trig_time)
czti_skymap = make_disc_from_coords(ra=ra_czti, dec=dec_czti, radius=np.deg2rad(4.6))

# Defining maps for 70, 90 and 110 deg contours in the skymap
czti_contours = []
czti_contour_angles = [70, 90, 110]
for i in czti_contour_angles:
    czti_contours.append(make_disc_from_coords(ra=ra_czti, dec=dec_czti, radius=np.deg2rad(i)))

# Define the maps for 90% and 50% contours
contour_50 = make_contours(skymap=ligo_skymap,cum_limit=0.5)
contour_90 = make_contours(skymap=ligo_skymap,cum_limit=0.9)


# Plotting begins
print('Beginning Plotting')
ax = plt.axes(projection='astro hours mollweide')
ax.grid(color='gray')
# Plot the original LIGO skymap
print('Plotting the main skymap')
ax.imshow_hpx(ligo_skymap, cmap='cylon')
# Plot the Earth
print('Plotting Earth')
ax.contourf_hpx(earth_skymap, levels=[0.5, 1.5], colors=['k'], alpha=0.5) 
# Plot the CZTI FoV
print('Plotting CZTI FoV')
ax.contourf_hpx(czti_skymap, levels=[0.5,1.5], colors = ['b'], alpha=0.5)

# Plot the contours. These are currently hardcoded to 50% and 90%
print('Plotting contours for skymap')
cs_50 = ax.contour_hpx(contour_50,  levels=[0.5],colors=['k'], linewidths = [1], alpha=0.5)
fmt={cs_50.levels[0]:'50%'}
ax.clabel(cs_50,inline=True, fmt=fmt, fontsize=5)

cs_90 = ax.contour_hpx(contour_90,  levels=[0.5],colors=['k'], linewidths = [1], alpha=0.5)
fmt={cs_90.levels[0]:'90%'}
ax.clabel(cs_90,inline=True, fmt=fmt, fontsize=5)

# Plot contours of CZTI pointing
print('Plotting contours for CZTI')
for i in range(len(czti_contour_angles)):
    contour = ax.contour_hpx(czti_contours[i],  levels=[0.5],colors=['k'], linewidths = [1, 2, 1][i], alpha=0.5)
    fmt={contour.levels[0]:'{} deg'.format(czti_contour_angles[i])}
    ax.clabel(contour,inline=True, fmt=fmt, fontsize=8)

# Show the max_prob
if args.show_transient == True:
	ax.contour_hpx(trans_skymap, levels=[0.5], colors = ['k'], linestyles=['--'], linewidths=[0.5])

# Title, legend and other text
# plt.title('LIGO Localization Map with Earth Occultation from AstroSat')
#Title
plt.text(0.5,1,'LIGO Localization Map with Earth Occultation from AstroSat\n{}'.format(name), fontsize=12, ha='center', va='bottom', transform=ax.transAxes)
# Other Information
plt.text(1,-0.05,'AstroSat coverage = {:2.2f}%'.format(ligo_skymap[earth_skymap==0].sum()), ha='right', va='top', transform=ax.transAxes)	
plt.text(1,-0.14,'Trigger Time = {} UTC'.format(utc_time), ha='right', va='top', transform=ax.transAxes)
# Custom Handles for the legend
custom_lines = [Line2D([0],[0], linewidth=10, color='k', alpha=0.5),
                Line2D([0],[0], linewidth=10, color='b', alpha=0.5)]

plt.legend(custom_lines, ['Earth','CZTI Pointing'], loc='upper left', bbox_to_anchor=(0,0), frameon=False)

# Save the skymap
plt.savefig(output_file+'.png')
plotfile.savefig()

# Close the plotfile
plotfile.close()
