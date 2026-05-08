#!/home/czti/miniconda3/bin/python3.7

import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.table import Table
import glob
import argparse
from matplotlib.backends.backend_pdf import PdfPages
import astropy.units as u
from scipy.interpolate import griddata
from scipy.integrate import simps
from matplotlib import cm
from matplotlib.gridspec import GridSpec
import os
import matplotlib
matplotlib.use('Agg')


def get_param(args):
    grid_dir = args.grid_dir
    alpha = args.aplha
    beta = args.beta
    epeak = args.ep
    t_src = args.ts
    spec = args.type
    res = args.res
    norm = args.norm

    return grid_dir, alpha, beta, epeak, t_src, spec, norm, res


def powerlaw(E, alpha=-1.0, norm=1.0):
    """
    Returns PHOTONS/s/cm^2/keV from powerlaw using given parameters

    Required inputs:
    E = energy array in keV
    Optional inputs:
    alpha = power law index , default = -1.0
    norm = normalisation constant for the powerlaw , default = 1

    Returns:
    Total number of PHOTONS/s/cm^2/keV
    """
    return norm*(E**(alpha))


def band(E, alpha=-1.0, beta=-2.5, E_peak=250*u.keV, norm=1.0):
    '''
    Returns the spectrum for an associated band function in photons/cm^2/s/keV

    Required Inputs:
    E = energy array (keV)
    Optional inputs:
    alpha = first power law index of the band function, default = -1.0
    beta = second powerlaw index of the band function, default = -2.5
    E_peak = characteristic energy in keV, default = 250  (keV)
    norm = normalisation constant for the band function, default = 1

    Returns:
    Counts at an energy E in photons/cm^2/s/keV
    '''

    E0 = E_peak/(2 + alpha)
    pho_flux = np.zeros(len(E))

    mask = E<= (alpha-beta)*E0

    pho_flux[mask] = norm*((E[mask]/100.)**(alpha))*np.exp(-E[mask]/E0)
    pho_flux[~mask] = norm*((abs((alpha-beta)*E0)/100.)**(alpha-beta))*((E[~mask]/100.)**(beta))*np.exp(beta-alpha)

    return pho_flux
    

def model(E, alpha=-1.0, beta=-2.5, E_peak=250.0*u.keV, norm=1.0,typ="powerlaw"):
    """
    Returns PHOTONS/s/cm^2/keV from band or powerlaw based on input typ

    Required inputs:
    E = energy array (keV)
    Optional inputs:
    alpha = first power law index of the band function, default = -1.0
    beta = second powerlaw index of the band function, default = -2.5
    E_peak = characteristic energy in keV, default = 250  (keV)
    norm = normalisation constant for the band function, default = 1 
    typ = string to set the function to be used band or powerlaw, default = "band" 

    Returns:
    PHOTONS/s/cm^2/keV
    """
    if (typ == "powerlaw"):
        return powerlaw(E, alpha, norm)
    else:
        return band(E, alpha, beta, E_peak, norm)


def filter_mm_sim_files(files, e_lo=20.0, e_hi=200.0):
    filenames=[]
    for f in files:
        hdr = fits.open(f)[0].header
        en = hdr["ENERGY"]
        if (en>=e_lo) & (en<=e_hi):
            filenames.append(f)
        else:
            continue
    return filenames


def simulated_dph(pnt, theta, phi, typ, t_src, alpha, beta, E_peak, A, e_lo=70.0, e_hi=260.5):
    """
    Function that creates simulated dph and badpixmap
    from given simulated data and badpix files respectively.
    """
    filenames = glob.glob(pnt + "/T{th:06.2f}_P{ph:06.2f}/*.fits*".format(th=theta, ph=phi))
    filenames.sort()
    filenames = filter_mm_sim_files(filenames)
    print("No. of fits files for  this direction :", len(filenames))
    pix_cnts = np.zeros((16384, len(filenames)))
    en = np.arange(5.0, 261.0, 0.5)
    sel = (en >= e_lo) & (en <= e_hi)
    en_range = np.zeros(len(filenames))

    E = np.array([])

    for i, f in enumerate(filenames):
        print("---------------------------------------------------------")
        print("Reading file : ", f)
        print("---------------------------------------------------------")
        data = fits.getdata(f)
        fits_file = fits.open(f)
        hdr = fits_file[0].header
        E = np.append(E, float(hdr["ENERGY"]))
        data[:, ~sel] = 0.
        pix_cnts[:, i] = data.sum(1)*model(np.array([E[i]]), alpha, beta, E_peak, A, typ)/55.5

    print("Energies in the directory are : ", E)
    pix_cnts_total = np.zeros((16384,))

    for i in range(16384):
        pix_cnts_total[i] = simps(pix_cnts[i, :], E)
        if (pix_cnts_total[i] < 0):
            pix_cnts_total[i] = simps(pix_cnts[i,:][::-1], E[::-1])

    quad0pix = pix_cnts_total[:4096]
    quad1pix = pix_cnts_total[4096:2*4096]
    quad2pix = pix_cnts_total[2*4096:3*4096]
    quad3pix = pix_cnts_total[3*4096:]

    quad0 = np.reshape(quad0pix, (64, 64), 'F')
    quad1 = np.reshape(quad1pix, (64, 64), 'F')
    quad2 = np.reshape(quad2pix, (64, 64), 'F')
    quad3 = np.reshape(quad3pix, (64, 64), 'F')

    sim_DPH = np.zeros((128, 128), float)

    sim_DPH[:64, :64] = np.flip(quad0, 0)
    sim_DPH[:64, 64:] = np.flip(quad1, 0)
    sim_DPH[64:, 64:] = np.flip(quad2, 0)
    sim_DPH[64:, :64] = np.flip(quad3, 0)

    return sim_DPH*t_src


def resample(image, pixsize):
    """
    Take a 128 x 128 pixel image, and rebin it such that
    new pixels = pixsize x pixsize old pixels
    """
    assert pixsize in [1, 2, 4, 8, 16]# return error and exit otherwise
    imsize = int(128/pixsize)
    newimage = np.zeros((imsize, imsize))
    for xn, x in enumerate(np.arange(0, 128, pixsize)):
        for yn, y in enumerate(np.arange(0, 128, pixsize)):
            newimage[xn, yn] = np.nansum(image[x:x+pixsize, y:y+pixsize])
            # Nansum is important as sum of masked array can be nan
    return newimage


def plot_binned_dph(fig, ax, ax_title, image, pixbin, colormap):
    """
    Plots a dph of a given binning

    Inputs:
    fig = figure to which the ax object belongs
    ax = axis object
    ax_title = title required 
    image = the image to be plotted 
    pixbin = the resampling bin size 
    """

    im = ax.imshow(resample(image, pixbin), cmap=colormap, interpolation='none')
    ax.set_title(ax_title, fontsize=8)
    ax.set_xlim(-1, 128/pixbin - 0.5)
    ax.axvline(x=-0.75, ymin=0, ymax=64, linewidth=5, color='k')
    ax.spines['left'].set_position(('data', -0.5))
    ax.set_yticklabels([])
    ax.xaxis.set_ticks(np.arange(0, 128/pixbin, 16/pixbin))
    ax.set_xticklabels(np.arange(0, 128, 16))
    cb = fig.colorbar(im, ax=ax, cmap=colormap, fraction=0.046, pad=0.04)
    cb.ax.tick_params(labelsize=8)

    return 0


if __name__ == '__main__':

    parser = argparse.ArgumentParser(description='Code used to generate DPH using massmodel simulations')
    parser.add_argument('th', help='Theta of the grid point', type=float)
    parser.add_argument('ph', help='Phi of the grid point', type=float)
    parser.add_argument('--grid_dir', help='Path for the MM simualtion folder', type=str, default='/mnt/nas_czti/massmodelgrid')
    parser.add_argument('--aplha', help='Powerlaw index', type=float, default=-1)
    parser.add_argument('--beta', help='Band function index', type=float, default=-3.2)
    parser.add_argument('--ep', help='E_peak for the band function', type=float, default=300)
    parser.add_argument('--type', help='Specturm to be used -- powerlaw/band', type=str, default='band')
    parser.add_argument('--ts', help='Exposure time in sec', type=float, default=100)
    parser.add_argument('--norm', help='Normalisation constant for the spectrum', type=float, default=1.0)
    parser.add_argument('--res', help='Resolution of the DPH, 1 for pixel scale, 16 for detector scale, admissible values are 2,4,8,16', default=8)
    parser.add_argument('--out', help='Stem to be appended for output file', type=str, default='')

    args = parser.parse_args()

    theta = args.th
    phi = args.ph

    grid_dir, alpha, beta, E_peak, t_src, spec, norm, res = get_param(args)

    plotfile = PdfPages(args.out+'Simulated_DPH_T_{th}_P_{ph}.pdf'.format(th=theta, ph=phi))
    
    sim_dph = simulated_dph(grid_dir, theta, phi, spec, t_src, alpha, beta, E_peak, norm)

    fig = plt.figure(figsize=(6, 6))
    gs = GridSpec(nrows=2, ncols=2)

    for pix, res in enumerate([1, 4, 8, 16]):
        ax = plt.subplot(gs[pix])
        if spec == "band":
            plot_binned_dph(fig, ax, "Resolution {r}".format(r=res), sim_dph, res, cm.viridis)
        else:
            plot_binned_dph(fig, ax, "Resolution {r}".format(r=res), sim_dph, res, cm.viridis)

    plt.text(0.5, 0.95, "Simulated Mass Model DPH", ha='center', va='top', transform=fig.transFigure)
    plt.text(0.5, 0.9, "for Theta={t:06.2f}, Phi={p:06.2f}".format(t=theta, p=phi), ha='center', va='bottom', transform=fig.transFigure)
    plotfile.savefig()
    plotfile.close()
