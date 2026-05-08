#!/usr/bin/env python3

import argparse
from astropy.io import fits
import numpy as np
from astropy.table import Table, Column
from scipy.integrate import quad as quad
import glob


def pixel_row(quad_map, quad_id, det_id, pix_id):

    det_id = np.array(det_id, dtype='int32')
    pix_id = np.array(pix_id, dtype='int32')

    ind_detx = (det_id % 4)*16 + (pix_id % 16)
    ind_dety = (det_id//4)*16 + (pix_id//16)

    detx = 63*quad_map[quad_id, 0] - ((-1)**(quad_map[quad_id, 1]))*ind_detx
    dety = 63*quad_map[quad_id, 1] - ((-1)**(quad_map[quad_id, 0]))*ind_dety

    pix_row = quad_id*4096 + detx*64 + dety
    return pix_row


def pix_id(badpix_file, quadmap, pixrownum=np.array([]), pixflag=np.array([])):
    '''
    Takes the badpix fits file and reads all the 16384 pixls and their
    corresponding pixel flags and then filters out the pixles which have
    the required flag. Flags here represent the pixel behavior.
    '''
    f = glob.glob(badpix_file+'*badpix*.fits')[0]
    for i in range(4):
        # The quadrant data in badpix_file runs from extensions 1 to 4      
        quad_data = fits.getdata(f, i+1)
        quad_pixrow = pixel_row(quad_map, i, quad_data['DETID'],\
            quad_data['PIXID'])

        pixrownum = np.concatenate((pixrownum, quad_pixrow))

        quad_flag = quad_data['PIX_FLAG']
        pixflag = np.concatenate((pixflag, quad_flag))

    tab = Table()
    tab.add_column(Column(pixrownum), name='PIXROW')
    tab.add_column(Column(pixflag), name='flag')
    tab.sort('PIXROW')

    return tab['flag']


def threholds(threhold_file):

    # Fill zeros with module median values
    f = glob.glob(threhold_file+'*thresholds.fits')[0]
    data = fits.getdata(f, 1)
    for quad in range(4):
        for mod in range(16):
            lld_zeros = (data['quad'] == quad) & (data['detid'] == mod) &\
                (data['lld'] == 0)
            uld_zeros = (data['quad'] == quad) & (data['detid'] == mod) &\
                (data['uld'] == 0)
            lld_median = np.median(data['lld'][~lld_zeros])
            uld_median = np.median(data['lld'][~uld_zeros])
            data['lld'][lld_zeros] = lld_median
            data['uld'][uld_zeros] = uld_median

        pixrownum = pixel_row(quad_map, data['quad'].astype(int),
            data['detid'].astype(int), data['pixid'].astype(int))

        tab = Table()
        tab.add_column(Column(pixrownum), name='PIXROW')
        tab.add_column(Column(data['lld'], dtype=int), name='lld')
        tab.add_column(Column(data['uld'], dtype=int), name='uld')
        tab.sort('PIXROW')

        lld = tab['lld']
        uld = tab['uld']
        lld[lld > 500] = 40

        return lld, uld


def get_PI_bins(args):

    e_min = args.emin
    e_max = args.emax
    e_step = args.ebin
    e_low = np.arange(e_min, e_max+0.25, e_step)
    e_high = np.arange(e_min+0.5, e_max+0.75, e_step)

    return e_low, e_high


def gauss(x, mu, sigma):
    return (1/(sigma*np.sqrt(2*np.pi)))*np.exp(-(x-mu)**2/(2*sigma**2))


def sigma(en):
    return (-2.2 + 83.9/np.sqrt(en))*en/235.


def rmf(e_low, e_high, rsp_mat=512):
    re_dist = np.zeros((512, rsp_mat))
    for i in range(re_dist.shape[0]):
        for j in range(re_dist.shape[1]):
            re_dist[j][i] = quad(gauss, e_low[j], e_high[j], args=(e_low[i], 
                sigma(e_low[i])))[0]

    return re_dist


def get_input_en(args):
    files = glob.glob(args.dir+'/*fits*')
    tab = Table(names=['Energy', 'File'], dtype=['f4', 'S128'])
    for i in files:
        data = fits.open(i)[0]
        energy = data.header['ENERGY']
        if energy not in tab['Energy']:
            tab.add_row([energy, i])
    tab.sort('Energy')

    return tab['File'], tab['Energy']


def arf(filelist, en, erange, mask, lld, uld):
    spec = np.zeros((len(erange), len(en)))
    for ind, f in enumerate(filelist):
        hdu = fits.open(f)[0]
        data = hdu.data
        for i in range(len(data)):
            data[i, :] = data[i, :]*mask[i]
            data[i, :lld[i]] = 0
            data[i, uld[i]:] = 0
        spec[:, ind] = data.sum(0)
    eff_area = spec/55.5
    return eff_area


def write_rsp(args, sim_en, rsp_mat):

    rsp_file = glob.glob(args.rsp+'*.rsp')[0]
    pre = sim_en[1]-sim_en[0]

    hdu = fits.open(rsp_file, mode='update')
    hdu[2].header['NAXIS2'] = len(rsp_mat[0])
    hdu[2].data['ENERG_LO'] = sim_en - np.ediff1d(sim_en, to_begin=pre)/2.
    hdu[2].data['ENERG_HI'] = sim_en + np.ediff1d(sim_en, to_begin=pre)/2.

    for i in range(len(rsp_mat[0])):
        hdu[2].data['MATRIX'][i] = rsp_mat[:, i]

    for i in range(3):
        fits.append(args.dir+'.rsp', hdu[i].data, header=hdu[i].header,\
            overwrite=True)

    return None


if __name__ == "__main__":

    parser = argparse.ArgumentParser(epilog='''Code for rsp file
        generation for CZTI. Whne provided with badpix file to account for bad pixles, thresholds file to set LLD and ULD; it take the mass modell simulation files to generate the response matrix in a given energy range''')
    parser.add_argument('--outname', help='Name of the output reponse file',\
        type=str, default='sim')
    parser.add_argument('--bdpix', help='path for badpix file', type=str, 
        default='/home/czti/fluxlimits_codes/')
    parser.add_argument('--thresh', help='path for LLD file', type=str, 
        default='/home/czti/fluxlimits_codes/')
    parser.add_argument('--dir', help='Dirctory path for MM simulations',
        type=str, default='./')
    parser.add_argument('--rsp', help='Path for .rsp file template',
        type=str, default='/home/czti/fluxlimits_codes/')
    parser.add_argument('--flag', help='Required flag for pixel', type=int, 
        default=0)
    parser.add_argument('--emin', help='Lowest PI energy', type=float, 
        default=5.0)
    parser.add_argument('--emax', help='Highest PI energy', type=float, 
        default=260.5)
    parser.add_argument('--ebin', help='Width of PI energy bin', type=float, 
        default=0.5)

    args = parser.parse_args()

    # Checking the input directions
    grd_pnts = glob.glob(args.dir + 'T*_P*')

    if len(grd_pnts) > 1:
        print("\nMultiple directions found")
    elif len(grd_pnts) == 0:
        print("\nNo directions found; Please check the path of MM simulation")
        raise SystemExit
    else:
        print("\nSingle directions found")

    for i in grd_pnts:

        args.dir = i

        print("\nGenerating response for" + i)

        # Mapping used to relate a pixel with given qudid, detid, pixid to
        # the corresponding row in mssmodel simulation output
        quad_map = np.array([[0, 1], [1, 0], [1, 0], [0, 1]])

        # Gets the pixel flags
        print("\nExtracting the pixel flags from the badpix file\t")
        pixflag = pix_id(args.bdpix, quad_map)
        print('   ... done\n')

        # Slects the pixels with required flag
        mask = np.ones(len(pixflag))
        mask[np.where(pixflag != args.flag)] = 0

        # Get PI bins
        print("Generating PI bins")
        e_low, e_high = get_PI_bins(args)
        print('   ... done\n')

        # Generate RMF
        print("Generating the RMF")
        re_dist_mat = rmf(e_low, e_high)
        print('   ... done\n')

        # Get lld and uld from thresholds file
        print("Extracting LLD and ULD from the thresholds fits file")
        lld, uld = threholds(args.thresh)
        print('   ... done\n')

        # Get input files and their energies
        print("Reading the input MM simulation files")
        filelist, sim_en = get_input_en(args)
        print('   ... done\n')

        # Get ARF
        print("Generating the ARF")
        eff_area = arf(filelist, sim_en, e_low, mask, lld, uld)
        print('   ... done\n')

        # Compute RSP
        print("Generating the RSP")
        rsp = np.dot(re_dist_mat, eff_area)
        print('   ... done\n')

        # Writing the output
        print('Writing the response matrix into the output file')
        write_rsp(args, sim_en, rsp)
        print('   ...done\n')
