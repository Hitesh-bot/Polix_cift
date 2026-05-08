#!/usr/bin/env python3

import argparse
import os, glob
import subprocess as subp
from matplotlib import pyplot as plt
from astropy.io import fits


def run_cztbindata(args):
    quad_clean = args.infile
    mkf = glob.glob('*.mkf')[0]
    badpix = glob.glob('*quad_badpix.fits')[0]
    livetime = glob.glob('*quad_livetime.fits')[0]
    outstem = args.outstem
    weights_file = args.outstem + '_weights.evt'

    names = ['src', 'bkg1', 'bkg2']
    for i, f in enumerate(quad_clean):
        for tbin in args.tb:
            print(tbin)
            print("cztbindata inevtfile={q} mkffile={m} badpixfile={b} livetimefile={l} outfile={o} outevtfile={w} maskWeight={mask} rasrc={ra} decsrc={dec} badpixThreshold={thres} outputtype={typ} timebinsize={tb} clobber='y' energyrange={en1}-{en2}".format(q=f, m=mkf, b=badpix, l=livetime, o=args.outstem+'_{t}'.format(t=tbin), w=weights_file, mask=args.mask, ra=args.ra, dec=args.dec, thres=args.thresh, typ=args.type, tb=tbin, en1=args.er[0], en2=args.er[1]))
            subp.call(["cztbindata inevtfile={q} mkffile={m} badpixfile={b} livetimefile={l} outfile={o} outevtfile={w} maskWeight={mask} rasrc={ra} decsrc={dec} badpixThreshold={thres} outputtype={typ} timebinsize={tb} clobber='y' energyrange={en1}-{en2}".format(q=f, m=mkf, b=badpix, l=livetime, o=args.outstem+'_'+str(tbin), w=weights_file, mask=args.mask, ra=args.ra, dec=args.dec, thres=args.thresh, typ=args.type, tb=tbin, en1=args.er[0], en2=args.er[1])], shell=True)

        if not os.path.isdir(names[i]+'_spectrum'):
            os.mkdir(names[i]+'_spectrum')
        subp.call(['mv *.lc {dir}'.format(dir=names[i]+'_spectrum')], shell=True)
        subp.call(['mv *.pha {dir}'.format(dir=names[i]+'_spectrum')],shell=True)

    return None


def plot_spec(args):
    src = glob.glob('src_spectrum/*0.1*.pha')
    bkg1 = glob.glob('bkg1_spectrum/*.pha')
    bkg2 = glob.glob('bkg2_spectrum/*.pha')
    c = ['r', 'g', 'b', 'y']
    for i, f in enumerate(src):
        if i==0:
            src_data = fits.getdata(f, 1)
            bkg1_data = fits.getdata(bkg1[i], 1)
            bkg2_data = fits.getdata(bkg2[i], 1)
            plt.plot(src_data['CHANNEL'], src_data['Counts'])
            #plt.plot(src_data['CHANNEL'], src_data['Counts']-bkg2_data['Counts'], 'g-')
            #plt.plot(bkg1_data['CHANNEL'], bkg1_data['Counts'], 'y-')
            #plt.plot(bkg2_data['CHANNEL'], bkg2_data['Counts'], 'g-')
    plt.show()
    return None         


if __name__ == "__main__":

    parser = argparse.ArgumentParser('Snippet used to extract src, bkg spectra')
    parser.add_argument('-i', '--infile', help='Input quad_clean files (src)\
        and (bkg 1, 2)', type=str, action='append')
    parser.add_argument('--outstem', help='Stem for output file', 
        default='lc_spec', type=str)
    parser.add_argument('--mask', help='Apply maskweights of not', default='no')
    parser.add_argument('--ra', help='RA of the source', default=0.0, type=float)
    parser.add_argument('--dec', help='DEC of source', default=0.0, type=float)
    parser.add_argument('--thresh', help='Badpix threshold', default=0, type=int)
    parser.add_argument('--type', help='Output files(lc/spec/both', 
        default='both', type=str)
    parser.add_argument('-b', '--tb', help='Binning time \
        default=[0.01, 0.1, 1]', action='append', type=float)
    parser.add_argument('-e', '--er', help='Energy range, default\
        is 20-200', action='append', type=float)

    args = parser.parse_args()
    if args.tb is None:
        args.tb = [0.1, 1.0, 10.0]
    if args.er is None:
        args.er = [20, 200]
    
    run_cztbindata(args)

    #plot_spec(args)
