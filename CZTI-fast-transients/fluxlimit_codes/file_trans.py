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
parser.add_argument("path",type=str,help='Path for mkf fiile')

args= parser.parse_args()
path=args.path
subp.call(['rsync -zavhP --timeout=5 cztipoc@$arun:{p}/*.mkf .'.format(p=path)], shell=True)
subp.call(['rsync -zavhP --timeout=5 cztipoc@$arun:{p}/modeM0/*_bc.evt .'.format(p=path)], shell=True)
subp.call(['rsync -zavhP --timeout=5 cztipoc@$arun:{p}/modeM0/*_bc_livetime.fits .'.format(p=path)], shell=True)
subp.call(['rsync -zavhP --timeout=5 cztipoc@$arun:{p}/modeM0/*level2_quad_livetime.fits .'.format(p=path)], shell=True)
subp.call(['rsync -zavhP --timeout=5 cztipoc@$arun:{p}/modeM0/*level2_quad_badpix.fits .'.format(p=path)], shell=True)
