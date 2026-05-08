#!/usr/bin/env python2.7
import os,glob
from scipy import integrate
from scipy.interpolate import griddata
from astropy.io import fits 
from astropy.table import Table
from astropy.time import Time
import astropy.coordinates as coo
import astropy.units as u
import astropy.constants as const
import subprocess as subp
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap
import argparse

#Define Powerlaw and Band
def powerlaw(E, alpha):
    return E**alpha

def band(E, alpha, beta, Ep):
    mask = (alpha - beta)*Ep >= E
    return np.append((E[mask]/100)**alpha*np.exp(-E[mask]/Ep), ((alpha - beta)*Ep/100)**(alpha - beta)*np.exp(beta - alpha)*(E[~mask]/100)**beta)


#Define function to select spectral type
def spectra(typ, E, alpha, beta, Ep):
    if typ == 'powerlaw':
        return powerlaw(E, alpha)
    else:
        return band(E, alpha, beta, Ep)

#Function to calculate Total counts for each Thx and Thy
def countrate(typ, alpha, beta, Ep, qmask,inbase, flag):
    En=np.append(np.arange(20.0,41.0,5.0),np.arange(50.0,201,10.0))

    angles = np.loadtxt(inbase + '../eff_area_files/angle_list.txt')


    data = {En[k]: np.array([]) for k in range(En.size)}

    for i in range(En.size):
        data[En[i]] = np.loadtxt( inbase + '../eff_area_files/angle_eff_area_%d.0.txt'%En[i])

    K = np.zeros((1,3))
    K[:,:2] = angles


    eff_area = np.zeros((En.size, 4))
    for j in range(En.size):
        eff_area[j,:] =  data[En[j]][2:]
    eff_area[:,qmask] = 0

    K[0,2] = integrate.simps(eff_area[:,:].sum(1)*spectra(typ, En, alpha, beta, Ep) ,En)

    if flag=='True':
        np.savetxt(f'countrate_{alpha}.txt', K, '%3.1f\t\t%3.1f\t\t%2.3f', header = ' Thx\t\tThy\t\tN_Total')
    return K, data, angles

#Function to calculate fluxlimits for each Thx, Thy
def calc_fluxlimit(K, data, angles, tbin, typ, alpha, beta, Ep, qmask, inbase, far, flag, suffix):

    En=np.append(np.arange(20.0,41.0,5.0),np.arange(50.0,201.0,10.0))

    hdu = fits.open(inbase + 'rates/far{far:1.1f}_{tbin:s}_hist_tbin{tbin:s}.fits'.format(tbin=tbin, far=far))
    quad = np.array(["A", "B", "C", "D"])
    hu = hdu[1].header
    rates = np.array(
        [
            hu[f"RATE_{quad[0]}"],
            hu[f"RATE_{quad[1]}"],
            hu[f"RATE_{quad[2]}"],
            hu[f"RATE_{quad[3]}"],
        ]
    )
    ind = np.argsort(rates)
    rates.sort()
    mean = np.mean(rates[:3])
    sigma = np.std(rates[:3])
    if rates[3] > mean + 3 * sigma:
        quadsorted = [quad[i] for i in ind]
        badquad = quadsorted[3]
        quad = np.delete(quad, np.where(quad == badquad))
        
    cutoff_rate = 0
    for i in range(quad.size):
        cutoff_rate = cutoff_rate + hdu[1].header['RATE_%s' %quad[i]]
    norm = cutoff_rate / K[0,2]

    F = np.zeros((1,3))
    F[:,:2] = angles

    p = spectra(typ, En, alpha, beta, Ep)*En*(norm*u.keV.to(u.erg))/float(tbin)/frequency
    F[0,2] = integrate.simps(spectra(typ, En, alpha, beta, Ep)*En,En)*(norm*u.keV.to(u.erg))/float(tbin)
    if flag=='True':
        subp.call("pwd", shell=True)
        tab = Table(names = ("Thx", "Thy", "Flux"))
        tab.add_row(F[0])
        tab.write(f"../Products/tbin_{tbin}_Fluxlimit.txt", format="ascii", delimiter="\t", overwrite=True)
        
    np.savetxt(
        f"quads_used_{tbin}.txt",
        quad,
        "%s",
        header="Quadrants used in this analysis",
        )

    return F,p


def find_alpha(args,alp,En,freq,radio_freq,radio_flu, tbin):
    req_i=[]
    diff=[]
    for i in alp:
        K, data, angles = countrate(args.spectra, i, args.beta, args.E_peak, args.mask_quad,args.inbase, 'False')
        F,p = calc_fluxlimit(K, data, angles, tbin, args.spectra, i, args.beta, args.E_peak, args.mask_quad,args.inbase, args.far, 'False', '_iterated')
        p=p/1e-23 ## p is in ergs/s/cm^2/Hz, converting to Jansky
        En_ref_ind = np.where(En==100.0)[0][0]
        x_ref = freq[En_ref_ind]
        y_ref=p[En_ref_ind]
        x=np.arange(1e9,1e20,1e18)
        #print"Finding the slope with reference point ({fq}, {fl}) so that it is consistent wit radio flux".format(fq=x_ref, fl=y_ref)
        def line(x):
            y = np.power(10,np.log10(y_ref) + (i+1)*(np.log10(x) - np.log10(x_ref))) 
            return y
        y_plot = line(x)
        yy = line(radio_freq)
        diff.append(abs(yy-radio_flu))
    inde = np.where(diff==np.min(diff))[0][0]
    req_i.append(alp[inde])
    return req_i[0]


def outfile(args, alp_bin, tbin, flag, rfluence='None'):
    if flag=='Simple':
        flux_limits_files = glob.glob('../Products/tbin*_Fluxlimit.txt')
        flux_limits_files.sort()
        tab = Table(names = ("tbin", "Thx", "Thy", "Flux"))
        for i in range(len(flux_limits_files)):
            binsize = flux_limits_files[i].split('_')[1]
            limits = Table.read(flux_limits_files[i],format='ascii')
            tab.add_row([binsize, limits[0][0], limits[0][1], limits[0][2]])
            tab.write(f"../Products/{args.outname}_Fluxlimits_{args.alpha}.txt",format='ascii',delimiter='\t',overwrite=True)
    elif flag!='FRB':
        tab = Table(names=('tbin', 'alpha','Radio Flux (Jy)', 'fwhm (ms)','X-ray Flux','X-ray Fluence','Ratio (in terms of 1e9)'))
        flux_limits_files = glob.glob('../Products/tbin*_Fluxlimit.txt')
        flux_limits_files.sort()
        for i in range(len(flux_limits_files)):
            limits = Table.read(flux_limits_files[i],format='ascii')
            flux = np.array(limits['Flux'])[0]
            if args.rflux is not None:
                ratio = flux*float(tbin[i])/(args.rflux*args.fwhm*1e6*(1e-23))/1e9
            elif rfluence is not None:
                ratio = flux*float(tbin[i])/(args.rfluence*1e6*(1e-23))/1e9
                tab.add_row([tbin[i], alp_bin[i], args.rflux, args.fwhm, flux, flux*float(tbin[i]), ratio])
        tab.write(f'../Products/{args.outname}_Fluxlimits_{args.alpha}.txt',format='ascii',delimiter='\t',overwrite=True)
    elif flag=='FRB':
        tab_ite = Table(names=('tbin', 'alpha','Radio Flux (Jy)','fwhm (ms)','X-ray Flux','X-ray Fluence', 'Ratio (in terms of 1e9)'))
        flux_limits_ite_files = glob.glob('../Products/tbin*_iterated.txt')
        flux_limits_ite_files.sort()
        for i in range(len(flux_limits_ite_files)):
            limits_ite = Table.read(flux_limits_ite_files[i],format='ascii')
            flux_ite = np.array(limits_ite['Flux'])[0]
            ratio_ite = flux_ite*float(tbin[i])/(args.rflux*args.fwhm*1e6*(1e-23))/1e9 
            tab_ite.add_row([tbin[i], alp_bin[i], args.rflux, args.fwhm, flux_ite, flux_ite*float(tbin[i]), ratio_ite])
        tab_ite.write(f'../Products/{args.outname}_Fluxlimits_iterated.txt',format='ascii',delimiter='\t',overwrite=True)


if __name__ == "__main__":

    parser = argparse.ArgumentParser()

    # parser.add_argument("mkffile", type = str, help = " Level 1 mkf file")
    parser.add_argument("trigtime", type = str, help = "Trigtime in YYYY-MM-DDTHH:MM:SS format")
    parser.add_argument("outname", type = str, help = "stem for final file")
    parser.add_argument("--rfreq", type = float, help = "radio frequency")
    parser.add_argument("--fwhm", type = float, help = "FWHM of FRB")
    parser.add_argument("--rflux", type = float, help = "radio flux")
    parser.add_argument("--rfluence", type = float, help = "radio fluence")
    parser.add_argument("-b", "--tbin", help="Binning times default=[0.1, 1.0, 10.0]", action='append')	
    parser.add_argument("--only_map", dest='only_map', action='store_true') # If option not given, args.plotlc becomes False
    parser.add_argument("--mask_quad", nargs='+',type = int, help = 'List of bad quadrants if any', default=[] )
    parser.add_argument("--spectra", type = str, help = " Spectra type (powerlaw or band), default is Powerlaw with alpha = -1", default = 'powerlaw')
    parser.add_argument("--alpha", type = float, help = "Photon powerlaw index for powerlaw function and band function, default = -1 ", default = -1)
    parser.add_argument("--beta", type = float, help = " Beta value for Band function", default = -1)
    parser.add_argument("--E_peak", type = float, help = "Epeak value for Band function", default = 150)
    parser.add_argument("--inbase", type = str, help = "Base directroy for pixarea and angle files, default is current dir", default = './')
    parser.add_argument("--far", type = float, help = "False alarm rate, default is 0.1", default = 0.1)
    parser.add_argument("--outbase", type = str, help = "Output pdf file prefix, default is none", default = '')


    args = parser.parse_args()
    #Load mkf file and convert Trig time
    print("Loading mkf data and calculating trigger time in AstroSat seconds...\n")
    # mkfdata = fits.getdata(args.mkffile, 1)
    mission_time = Time(args.trigtime) - Time('2010-01-01 00:00:00')
    trigtime = mission_time.sec

    alp=np.arange(-1,-3,-0.001)

    if args.tbin is None:
        tbin = ['0.1', '1.0', '10.0']
    else:
        tbin = args.tbin

    args.tbin = tbin
    # Calculate counterate from energy files.

    frequency = u.keV.to(u.J)/const.h.value
    En = np.append(np.arange(20.0,41.0,5.0), np.arange(50.0,200,10.0))
    freq = En*u.keV.to(u.J)/const.h.value
    alpha_bin =[]

    if args.rfreq is not None:
        radio_frequency = args.rfreq
        if args.rflux is not None:
            radio_flux = args.rflux
            print(f"Radio flux at a frequency {radio_frequency/1e6} MHz is {radio_flux} Jy.\n")
        else:
            print("No radio flux given.")
    else:
        radio_frequency = None
        


    print("Calculating countrate and fluxlimits...\n")

    for tb in tbin:
        print(f"Countrate and fluxlimit for tbin={tb}...\n")

        K, data,angles = countrate(args.spectra, args.alpha, args.beta, args.E_peak, args.mask_quad,args.inbase, 'True')
        F,p = calc_fluxlimit(K, data, angles, tb, args.spectra, args.alpha, args.beta, args.E_peak, args.mask_quad,args.inbase, args.far, 'True', '')
        if radio_frequency is not None:
            final_alpha = find_alpha(args,alp,En,freq,radio_frequency,radio_flux, tb)
            print(f"Maximum value of power law index for tbin={tb} is {final_alpha}")
            alpha_bin.append(np.round(final_alpha,3))
            K, data, angles = countrate(args.spectra, final_alpha, args.beta, args.E_peak, args.mask_quad,args.inbase,'True')
            F,p = calc_fluxlimit(K, data, angles, tb, args.spectra, final_alpha, args.beta, args.E_peak, args.mask_quad,args.inbase, args.far,'True', '_iterated')
    
    if args.rfluence==None:
        flag='Simple'
        outfile(args, [args.alpha,args.alpha,args.alpha], tbin, flag, args.rfluence)
    elif args.rflux is not None:
        outfile(args, alpha_bin, tbin, 'FRB')
    else:
        outfile(args, [args.alpha,args.alpha,args.alpha], tbin, 'False', args.rfluence)
