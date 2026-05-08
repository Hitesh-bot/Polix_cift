import glob
import os
import subprocess
import argparse

def makeparser():
    parser = argparse.ArgumentParser()
    parser.add_argument('directory', type=str)
    parser.add_argument('orbit', type=str)
    return parser

def bindata(quad_cleanevt, mkffile, flag_badpix, quad_livet, tbin, orbit):
        quad_lc = 'T90/394922250.0/czti/orbit/36631_V1.0/' + orbit + '_' + str(tbin)+'_0'
        quad_weights = 'T90/394922250.0/czti/orbit/36631_V1.0/' + orbit + '_' + str(tbin)+'_0_weights.evt'
        print('\r\n','--------------------------------------------')
        print('cztbindata', 'inevtfile=' + quad_cleanevt,'mkffile=' + mkffile, 'badpixfile=' + flag_badpix)
        print('--------------------------------------------','\r\n')
        # Run cztbindata
        subprocess.call(['cztbindata', 'inevtfile=' + quad_cleanevt,
                                         'mkffile=' + mkffile, 'badpixfile=' + flag_badpix,
                                         'quadsToProcess=-', 'badpixThreshold=0',
                                         'livetimefile=' + quad_livet, 'outputtype=lc',
                                         'energyrange=-', 'generate_eventfile=yes',
                                         'timebinsize=' + str(tbin), 'outfile=' + quad_lc,
                                         'outevtfile=' + quad_weights, 'maskWeight=no',
                                         'rasrc=0.0', 'decsrc=0.0', 'clobber=yes',
                                         'history=yes', 'debug=no'])

parser = makeparser()
args = parser.parse_args()
obsid = args.directory
orbit = args.orbit
quad_cleanevt = glob.glob('data/processed/local_level2/' + obsid + '/czti/orbit/' + orbit + '/*quad_clean.evt')[0]
mkffile = glob.glob('data/processed/level2/' + obsid + '/czti/orbit/' + orbit + '/*.mkf')[0]
flag_badpix = glob.glob('data/processed/local_level2/' + obsid + '/czti/orbit/' + orbit + '/*quad_badpix.fits')[0]
quad_livet = glob.glob('data/processed/local_level2/' + obsid + '/czti/orbit/' + orbit + '/*quad_livetime.fits')[0]
tbin = [0.1, 1.0, 10.0]
for t_bin in tbin:
        bindata(quad_cleanevt, mkffile, flag_badpix, quad_livet, t_bin, orbit)
