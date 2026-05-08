import subprocess as subp
import argparse
import os
import numpy as np
from astropy.io import fits
from astropy.table import Table, Column

# Argument Parser
parser = argparse.ArgumentParser()
parser.add_argument("--bins", help="Binning for lightcurves in seconds (e.g., 0.1, 1.0, 10.0)", type=float, required=True)
parser.add_argument("--mkf", help="Path to MKF file", type=str, required=True)
parser.add_argument("--quadclean", help="Path to quad_clean.evt file", type=str, required=True)
parser.add_argument("--badpix", help="Path to quad_badpix.fits file", type=str, required=True)
parser.add_argument("--livetime", help="Path to quad_livetime.fits file", type=str, required=True)
parser.add_argument("--output", help="Path to save output files", type=str, required=True)

args = parser.parse_args()

binning = args.bins
if binning <= 0:
    raise ValueError("Binning value must be a positive number.")

print(f'Generating light curve with {binning}s binning.')

# Create output directory if it doesn't exist
os.makedirs(args.output, exist_ok=True)

# File paths from arguments
mkffile = args.mkf
quad_clean = args.quadclean
badpix = args.badpix
livetime = args.livetime

print("\nRunning LC generation for CZT")
quad_weights = os.path.join(args.output, f"quad_weights_{binning}s.evt")
quad_lc = os.path.join(args.output, f"lightcurve_{binning}s")

command = [
    'cztbindata',
    f'inevtfile={quad_clean}',
    f'mkffile={mkffile}',
    f'badpixfile={badpix}',
    f'livetimefile={livetime}',
    f'outfile={quad_lc}',
    'outputtype=lc',
    'maskWeight=n',
    'rasrc=0.0',
    'decsrc=0.0',
    f'timebinsize={binning}',
    'emin=20',
    'emax=200',
    f'outevtfile={quad_weights}',
    'badpixThreshold=0',
    'quadsToProcess=-',
    'generate_eventfile=y',
    'clobber=y',
    'history=y',
    'debug=n'
]
subp.call(command)

print(f"\nCZTI LC generation done")

