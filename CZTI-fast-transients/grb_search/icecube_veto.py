import plot
from astropy.table import Table
import numpy as np

plotflag = True
pdffolder = 'icecube_trig'
dirname = '20190502_A05_221T01_9000002888_level2'
orbitname = '19443_V1.0'
tmark = np.array([294600191,294600207])
tbin = 1.0
tmin = 294600180
tmax = 294600210
statfile = Table(names=['orbit','lctype','binning size','bg','rate','counts','t90'],dtype=['S12','S12','f8','f8','f8','f8','f8'])

statfile = plot.plot_veto_lc(plotflag,statfile,pdffolder,dirname, orbitname,tmark,tbin,tmin,tmax)
