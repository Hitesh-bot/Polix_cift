import glob
import os
import subprocess as subp
import argparse


parser = argparse.ArgumentParser(
    description="""
	"""
)

parser.add_argument(
    "--orbit",
    type=int,
    help="Names of orbits that you want to run the CZTI pipeline upon",
)
parser.add_argument(
    "--mkfThreshold",
    type=str,
    help="Path to mkfThresholds_transients.txt file",
)
args = parser.parse_args()

orbit = args.orbit
print("Run Pipeline orbits supplied -", orbit)
# mkf_threshold = "/home/czti/grb_search/mkfThresholds_transients.txt"
mkf_threshold = args.mkfThreshold

# for i, orbit in enumerate(orbits):
if type(orbit) == int:
    print("here")
    l1_files = glob.glob(f"level1/**/*{orbit}*cztM0_level1.fits", recursive=True)
    l1_files.sort()
    print(l1_files)

    ssl1_files = glob.glob(f"level1/**/*{orbit}*cztSS_level1.fits", recursive=True)
    ssl1_files.sort()
    print(ssl1_files)

    tct_files = glob.glob(f"level1/**/*{orbit}*tct", recursive=True)
    tct_files.sort()
    print(tct_files)

    mkf_files = glob.glob(f"level2/**/*{orbit}*.mkf", recursive=True)
    mkf_files.sort()
    print(mkf_files)

elif orbit is None:
    print(
        "No Orbits supplied to CZTI pipeline, Running it on ALL orbits in the folder ",
        os.getcwd(),
    )
    l1_files = glob.glob(f"*cztM0_level1.fits")
    l1_files.sort()
    print(l1_files)

    ssl1_files = glob.glob(f"*cztSS_level1.fits")
    ssl1_files.sort()
    print(ssl1_files)

    tct_files = glob.glob(f"*tct")
    tct_files.sort()
    print(tct_files)

    mkf_files = glob.glob(f"*.mkf")
    mkf_files.sort()
    print(mkf_files)

else:
    exit("Invalid orbit supplied")

print(orbit)

# Create output file names
l2_fits = [filename.replace("level1", "level2") for filename in l1_files]
hdr_files = [filename.replace(".fits", ".hdr") for filename in l1_files]
bunch_files = [filename.replace(".fits", "_bunch.fits") for filename in l1_files]
l2_evt = [filename.replace(".fits", ".evt") for filename in l2_fits]

ssl2_fits = [filename.replace(".evt", "_ssl2.fits") for filename in l2_evt]
sshdr_files = [filename.replace(".fits", ".hdr") for filename in ssl1_files]
ssbunch_files = [filename.replace(".fits", "_bunch.fits") for filename in ssl1_files]

bc_evt_files = [filename.replace(".evt", "_bc.evt") for filename in l2_evt]
bc_livetime = [filename.replace(".evt", "_bc_livetime.fits") for filename in l2_evt]
bc_bunch_files = [filename.replace(".evt", "_bc_bunch.fits") for filename in l2_evt]

gti_files = [filename.replace(".mkf", ".gti") for filename in mkf_files]

nc_files = [filename.replace("bc", "bc_nc") for filename in bc_evt_files]
nc_badpix_files = [
    filename.replace("bc.evt", "bc_nc_badpix.fits") for filename in bc_evt_files
]

datasel_files = [filename.replace("bc", "bc_ds") for filename in bc_evt_files]

sbc_livetime_files = [
    filename.replace("bc.evt", "quad_livetime.fits") for filename in bc_evt_files
]
sbc_files = [filename.replace(".evt", "_sbc.evt") for filename in nc_files]

hbc_files = [filename.replace(".evt", "_hbc.evt") for filename in sbc_files]

fc_files = [filename.replace(".evt", "_fc.evt") for filename in hbc_files]
fc_badpix_files = [
    filename.replace(".fits", "_fc.fits") for filename in nc_badpix_files
]

evtsing_files = [filename.replace(".evt", "_single.evt") for filename in hbc_files]
evtdoub_files = [filename.replace(".evt", "_double.evt") for filename in hbc_files]
quad_cleanevt = [filename.replace("bc", "quad_clean") for filename in bc_evt_files]
# flag_badpix = [
#     filename.replace(".fits", "_flag_badpix.fits") for filename in fc_badpix_files
# ]
flag_badpix = [
    filename.replace(".fits", "_quad_badpix.fits") for filename in l2_fits
]

# pixclean_files = [filename.replace("bc", "bc_ds_pc") for filename in bc_files]
# livetime = [filename.replace("bc.evt", "livetime.fits") for filename in bc_files]
# badpix = [filename.replace("bc.evt", "badpix.fits") for filename in bc_files]
# Run pipeline

total_files = len(bc_evt_files)
# Order of modules =
# science2event M0, science2event SS, pha2energy, bunchclean
# bunch clean, gti, noisy pix clean, datasel,
# super bunch clean, heavy bunch clean, flick pix clean,
# evt sep, evt cor, evt clean, flag badpix

# L2 Files needed to be downloaded = bc.evt, mkf, bc_bunch.fits, livetime.fits.
# L1 Files needed to be downloaded = l1.fits, ssl1.fits, tct file, L2 mkf file.

for i in range(total_files):
    s2e_command = (f"cztscience2event infile={l1_files[i]} TCTfile={tct_files[i]} "
      + f"outfile={l2_fits[i]} hdrInfoFile={hdr_files[i]} bunchfile={bunch_files[i]} "
      + f"nPackets=100000 clobber=y history=y debug=y")
    print(s2e_command)
    subp.call(s2e_command, shell=True)

    s2e_ss_command = (f"cztscience2event infile={ssl1_files[i]} TCTfile={tct_files[i]} "
      + f"outfile={ssl2_fits[i]} hdrInfoFile={sshdr_files[i]} bunchfile={ssbunch_files[i]} "
      + f"nPackets=100000 clobber=y history=y debug=y")
    print(s2e_ss_command)
    subp.call(s2e_ss_command, shell=True)

    pha2e_command = (f"cztpha2energy infile={l2_fits[i]} outfile={l2_evt[i]} "
      + f"tempextfile={ssl2_fits[i]} clobber=y history=y")
    print(pha2e_command)
    subp.call(pha2e_command, shell=True)

    bc_command = (f"cztbunchclean infile={l2_evt[i]}  bunchfile={bunch_files[i]} "
      + f"outfile={bc_evt_files[i]} livetimefile={bc_livetime[i]} outbunchfile={bc_bunch_files[i]} "
      + f"bunchdeftime=30 bunch_length_thresh=20 livetime_binsize=0.064 "
      + f"skipT1=0 skipT2=0 skipT3=0 clobber=y history=y")
    print(bc_command)
    subp.call(bc_command, shell=True)

    gti_command = (f"cztgtigen  eventfile={bc_evt_files[i]} mkffile={mkf_files[i]} "
      + f"thresholdfile={mkf_threshold} outfile={gti_files[i]} "
      + f"usergtifile=\"-\" minexposure=1.05 history=y clobber=y")
    print(gti_command)
    subp.call(gti_command, shell=True)

    nc_command = (f"cztnoisypixclean infile={bc_evt_files[i]} outfile={nc_files[i]} "
		  + f"outbadpixfile={nc_badpix_files[i]} clobber=y history=y")
    print(nc_command)
    subp.call(nc_command, shell=True)

    ds_command = (f"cztdatasel infile={nc_files[i]} gtifile={gti_files[i]} "
		  + f"gtitype='QUAD' outfile={datasel_files[i]} clobber=\'y\' history=\'n\' ")
    print(ds_command)
    subp.call(ds_command, shell=True)

    sbc_command = (f"cztsuperbunchclean infile={datasel_files[i]} inbunchfile={bc_bunch_files[i]} "
      + f"inlivetimefile={bc_livetime[i]} outlivetimefile={sbc_livetime_files[i]} outfile={sbc_files[i]} "
      + f"clobber=y history=y")
    print(sbc_command)
    subp.call(sbc_command, shell=True)

    hbc_command = (f"cztheavybunchclean infile={sbc_files[i]} inbunchfile={bc_bunch_files[i]} "
		  + f"outfile={hbc_files[i]} clobber=y history=y")
    print(hbc_command)
    subp.call(hbc_command, shell=True)

    fc_command = (f"cztflickpixclean infile={hbc_files[i]} inbadpixfile={nc_badpix_files[i]} "
		  + f"outfile={fc_files[i]} outbadpixfile={fc_badpix_files[i]} clobber=y history=y")
    print(fc_command)
    subp.call(fc_command, shell=True)

    evtsep_command = (f"czteventsep infile={fc_files[i]} outfile_single={evtsing_files[i]} "
		  + f"outfile_double={evtdoub_files[i]} writedblevt=y clobber=y history=y")
    print(evtsep_command)
    subp.call(evtsep_command, shell=True)

    evtcor_command = (f"cztevtencor infile={evtsing_files[i]} outfile='-' "
		  + f"applylld=y applyuld=y timegcor=y clobber=y history=y")
    print(evtcor_command)
    subp.call(evtcor_command, shell=True)

    evtclean_command = f'cztevtclean infile={evtsing_files[i]} outfile={quad_cleanevt[i]} \
		alphaval="0" vetorange="0" clobber=y isdoubleEvent=n history=y'
    print(evtclean_command)
    subp.call(evtclean_command, shell=True)

    flbp_command = f"cztflagbadpix nbadpixFiles=1 badpixfile={fc_badpix_files[i]} \
		outfile={flag_badpix[i]} clobber=y history=y debug=no"
    print(flbp_command)
    subp.call(flbp_command, shell=True)

    # remove all files except quad_clean.evt, quad_badpix.fits, quad_livetime.fits, l1.fits, ssl1.fits, tct file, L2 mkf file.
    subp.call(
        f"rm {bunch_files[i]} {hdr_files[i]} {bc_bunch_files[i]} {bc_evt_files[i]} \
              {bc_livetime[i]} {l2_evt[i]} {l2_fits[i]} {ssl2_fits[i]} {ssbunch_files[i]} \
              {sshdr_files[i]}",
        shell=True,
    )
    subp.call(
        f"rm {gti_files[i]} {datasel_files[i]} {nc_files[i]} {nc_badpix_files[i]} \
          {sbc_files[i]} {hbc_files[i]} {fc_files[i]} {evtsing_files[i]} {evtdoub_files[i]} \
          {fc_badpix_files[i]}",
        shell=True,
    )

print("Files", quad_cleanevt, flag_badpix, sbc_livetime_files, mkf_files)
# Move files to one folder
# if not os.path.isdir("all_orbits"):
#     os.mkdir("all_orbits")
# subp.call("mv *quad_clean.evt all_orbits/.", shell=True)
