#!/usr/bin/env python3.5

import os, glob, argparse
import subprocess as subp
import numpy as np
from scipy import integrate
from scipy.interpolate import griddata
from astropy.io import fits 
from astropy.table import Table
from astropy.time import Time
from astropy import coordinates as coo
from astropy import units as u
from astropy import constants as con
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages


class spectra:

    def __init__(self, en, args):

        self.en = en
        self.alpha = args.alpha
        self.beta = args.beta
        self.epeak = args.E_peak

        return None

    def powerlaw(self):

        return (self.en)**self.alpha

    def band(self):
        
        diff = self.alpha - self.beta
        cut = diff*self.epeak
        mask = self.en >cut
        spec_low = (self.en[mask]**self.alpha)*np.exp(-self.en[mask]/self.epeak)
        spec_high = ((diff*self.epeak)**(diff))*(self.en[~mask]**self.beta)*(np.exp(-diff))

        return np.append(spec_low, spec_high)


class calc_flux:

    def __init__(self, args):

        data = fits.getdata(args.mkf, 1)

        # Calculating trigger time in czti time frame

        mjd_ref = Time('2010-01-01T00:00:00')
        trig_time = Time(args.trigtime)
        czti_time = trig_time- mjd_ref
        czti_sec = czti_time.sec
        self.time = czti_sec

        # Ascertaining bi times

        if args.tbin == None:
            tbin = np.array([0.1, 1.0, 10.0])
        else:
            tbin = args.tbin

        self.tbin = tbin
        
        # Define spectrum and call it accordingly from the class 'spectra'

        self.en = np.append(np.arange(20.0,41.0,5.0),np.arange(50.0,201.0,10.0))
        self.spec = spectra(self.en, args)
        self.spec.powerlaw()



if __name__ == '__main__':
    
    parser = argparse.ArgumentParser(description='Code used to calculate upper limits on flux from count rate')
    parser.add_argument("mkf", type = str, help = " Level 1 mkf file")
    parser.add_argument("trigtime", type = str, help = "Trigtime in YYYY-MM-DDTHH:MM:SS format")
    parser.add_argument("outname", type = str, help = "stem for final file")
    parser.add_argument("--rfreq", type = float, help = "radio frequency")
    parser.add_argument("--fwhm", type = float, help = "FWHM of FRB")
    parser.add_argument("--rflux", type = float, help = "radio flux")
    parser.add_argument("-b", "--tbin", help="Binning times default=[0.1, 1.0, 10.0]", action='append') 
    parser.add_argument("--mask_quad", nargs='+',type = int, help = 'List of bad quadrants if any', default=[] )
    parser.add_argument("--spectrum", type = str, help = " Spectral type (powerlaw or band), default is Powerlaw with alpha = -1", default = 'powerlaw')
    parser.add_argument("--alpha", type = float, help = "Photon powerlaw index for powerlaw function and band function, default = -1 ", default = -1)
    parser.add_argument("--beta", type = float, help = " Beta value for Band function", default = -1)
    parser.add_argument("--E_peak", type = float, help = "Epeak value for Band function", default = 150)
    parser.add_argument("--inbase", type = str, help = "Base directroy for pixarea and angle files, default is current dir", default = './')
    parser.add_argument("--far", type = str, help = "False alarm rate, default is 0.1", default = 0.1)
    parser.add_argument("--outbase", type = str, help = "Output pdf file prefix, default is none", default = '')

    args = parser.parse_args()