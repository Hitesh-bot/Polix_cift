import os, sys
import copy
import subprocess
import argparse
import glob
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.gridspec as gridspec
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astropy.table import Table
from scipy.signal import savgol_filter
import datetime
##support scripts
import make_lightcurves, algorithms, all_plot
import pandas as pd
import sqlite3

def makeparser():
        """Make parser."""
        parser = argparse.ArgumentParser(
                description="""Program to process AstroSAT data and detect GRBs.
                Uses the czti pipeline to process the data and get light curves.
                Applies median filter to filter the data.
                Compare the peaks across quadrants and detect GRBs
                """,
                epilog="""Cutoff rate calculated from false alam rates.
                Last Update:
                """)
        """parser.add_argument('infolder', help='Folder(orbit number) on which' +
                                                'analysis needs to be done', type=str)
        parser.add_argument('outpath', nargs='?', default=None,
                                                help='Path for the creation of output' +
                                                'folders and files', type=str)
        parser.add_argument("outbase", nargs="?", default=None, type=str,
                                                help="Stem to be prepended to all output files.") """
        parser.add_argument('directories', help="Runs on which analysis needs to. Select from the given list. Default is none"
                                                , nargs='+',type=str)
        parser.add_argument('-p','--pipeline', type=str, choices=['yes','no','auto'],default='auto',
                                                help='Select "yes" to run pipeline, "no" to skip running pipeline'+
                                                'and "auto" if confused or do not care. By default I will assume you are confused :P')
        # parser.add_argument('-g','--grb',type=str,choices=['yes','no'],default='yes',
        # 					help='Select "yes" to run grb search, "no" to skip')
        parser.add_argument('-f', '--far', help='False alarm rate per quadrant' +
                                                'Default = 1', type=float, default=1.0)
        parser.add_argument("--timespan", "--ts", "--roi", help="Time span of" +
                                                "transient search. This is the region of interest" +
                                                "used in estimating FAR, default=100",
                                                type=float, default=4156)
        parser.add_argument("--filtertype", help="'median' or 'savgol'", type=str,
                                                default='savgol')
        parser.add_argument("-w", "--filterwidth", help="Filterwidth in seconds" +
                                                "Default=100", type=float, default=100)
        parser.add_argument("-o", "--filter_order", "--order", help="Polynomial" +
                                                "order for SG filter, default=2", type=int, default=2)
        parser.add_argument("-b", "--tbin", help="Bin sizes for output lc." +
                                                "Default = [0.1, 1.0, 10.0]", action="append",
                                                type=float)
        parser.add_argument("-t", "--threshold", help="Threshold count rate for" +
                                                "finding contiguous windows", type=float, default=0.0)
        parser.add_argument("--tclip", default=15.0, type=float, help="Time in" +
                                                "seconds to be clipped at the begining and at the" +
                                                "end of window after detrending")
        # parser.add_argument("--cutoffmethod",type=str,choices=['nsigma','cumsum','topN'],default='cumsum',
        # 					help='Select the type of method for getting cutoff rates for peak selection')
        parser.add_argument("-plot", "--plottype", choices=['png','pdf'], help="Type of output file to produce (png, pdf)", type=str, default='pdf')
        # parser.add_argument("--runtype",type=str,choices=['orbit','obs-id'],default='obs-id',
        # 					help="Option to run cutoff algorithm on each orbit or whole obs-id")
        parser.add_argument('-pf','--plotflag', action='store_true')
        parser.add_argument('-mvrm','--moveandremove',action='store_false',help='specify this argument to disable moving and removing of data files')
        parser.add_argument('-l', '--level', default=3, type=int, help='Pipeline level where processing should start')
        return parser


def process_input(args):
        """Manipulate the input arguments and set default values.
        If outbase is not given name of input folder is used.
        Default tbin is set as [0.1, 1.0, 10].
        For setting the tbin and tmin values - Get the tmin and tmax from the
        _bc.evt file, and take the intersection of the ranges from the ones given.
        Inputs:
        args - Arguments given by user after being parsed
        Variable used:
        bcevt -  Bunch clean event file
        tmin - time of 1st event in the bcevt file
        tmax - time of last event in the bcevt file
        Returns
        args - Modified arguments
        """
        # Put '/' in the end of infolder if it doesn't exist
        infolders=[]
        direcs = []
        #outpaths=[]
        #print args.directories

        #print args.directories
        for i in range(len(args.directories)):
                args.directories[i] = sorted(glob.glob('/home/czti/grb_search/data/level2/'+args.directories[i]))
                direcs = direcs + args.directories[i]
        for c_dir in range(len(direcs)):
                if(direcs[c_dir][-1] != '/'):
                        direcs[c_dir] = direcs[c_dir] + '/'
                infolders.append(sorted(glob.glob(direcs[c_dir]+'**/**/*V1.0')))
                #outpaths.append(glob.glob('/home/czti/grb_search/data/local_level2/'+args.directories[i]+'*/*/*/'))

        args.directories = direcs
        #print direcs

        # Set default outbase name if it is not specified
        # outbases=[]
        # for i in range(len(infolders)):
        # 	outbases.append(os.path.basename(os.path.dirname(infolders[i])))
        #print args.directories

        # Set default tbin if not given
        if (args.tbin==None):
                args.tbin = [0.1, 1.0, 10.0]

        # Check tbin value
        if max(args.tbin) > args.filterwidth:
                print('ERROR: Bin size cannot be larger than filterwidth')
                raise SystemExit
        return args,infolders,direcs

def search_dir():
        """Find all subdirectories and orbits
                Output : 
                        subdir = list of all obs-ids
                        orbits = list of all orbits
        """
        orbits=[]
        subdir=[os.path.basename(x) for x in sorted(glob.glob('/home/czti/grb_search/data/level2/*'))]
        return subdir

def make_outputdir(subdir, infolder):
        #Create local_level2 output directory structure
        if(glob.glob('/home/czti/grb_search/data/local_level2')==[]):
                subprocess.call("mkdir /home/czti/grb_search/data/local_level2",shell=True)	

        if(glob.glob('/home/czti/grb_search/data/local_level2/'+subdir)==[]):
                subprocess.call('mkdir '+subdir,cwd="/home/czti/grb_search/data/local_level2/",shell=True)
                subprocess.call("mkdir czti", cwd='/home/czti/grb_search/data/local_level2/'+subdir,shell=True)
                subprocess.call("mkdir czti/orbit", cwd='/home/czti/grb_search/data/local_level2/'+subdir,shell=True)
                for j in range(len(infolder)):
                        orbitname = os.path.basename(infolder[j])
                        if(glob.glob('/home/czti/grb_search/data/local_level2/'+subdir+'/czti/orbit/'+orbitname)==[]):
                                subprocess.call(['mkdir '+orbitname],cwd='/home/czti/grb_search/data/local_level2/'+subdir+'/czti/orbit/',shell=True)

        # if(glob.glob('csvfiles')==[]):
        # 	subprocess.call('mkdir csvfiles',shell=True)
        if(glob.glob('/home/czti/grb_search/interface/static/pdffiles')==[]):
                try: 
                        subprocess.call('mkdir /home/czti/grb_search/interface/static/pdffiles',shell=True)
                except: 
                        print('pdffiles directory exists')
        if(glob.glob('/home/czti/grb_search/interface/static/saa_rejects')==[]):
                try: 
                        subprocess.call('mkdir /home/czti/grb_search/interface/static/saa_rejects',shell=True)
                except: 
                        print('saa_rejects directory exists')
        # if(glob.glob('htmlfiles')==[]):
        # 	subprocess.call('mkdir htmlfiles',shell=True)
        # if(glob.glob('csvfiles/'+subdir)==[]):
        # 	subprocess.call('mkdir csvfiles/'+subdir,shell=True)
        # if(glob.glob('pdffiles/'+subdir)==[]):
        # 	subprocess.call('mkdir pdffiles/'+subdir,shell=True)
        # if(glob.glob('htmlfiles/'+subdir)==[]):
        # 	subprocess.call('mkdir htmlfiles/'+subdir,shell=True)

        return sorted(glob.glob('/home/czti/grb_search/data/local_level2/'+subdir+'/czti/orbit/*V1.0'))

def pipeline_run(p,orbit,outpath,outbase,tbin,mkffile,level):
        quad_lcs = []
        if(p=='yes'):
                print(outpath, outbase)
                quad_lcs = make_lightcurves.pipeline(orbit,outpath,outbase,tbin,mkffile,level)

        elif(p=='no'):
                quad_lcs = []
                for b in range(len(tbin)):
                        quad_lcs.append(outpath+outbase+'_'+str(tbin[b]))
                        
        elif(p=='auto'):
                pipeline_products = glob.glob(outpath+'/*.lc')
                if(pipeline_products==[]):
                        quad_lcs = make_lightcurves.pipeline(orbit,outpath,outbase,tbin,mkffile,level)
                else:
                        quad_lcs = []
                        for b in range(len(tbin)):
                                quad_lcs.append(outpath+outbase+'_'+str(tbin[b]))
        else:
                print("Wrong value of argument -p")
                raise SystemExit
        return quad_lcs

def create_tables(mdb):
        cur = mdb.cursor()
        # create events table
        cur.execute(""" 
                CREATE TABLE IF NOT EXISTS events (
                eventid text PRIMARY KEY,
                triggertime real,
                binsize real,
                method text,
                orbit text,
                obsid text,
                preSAA real, postSAA real,
                rank integer,
                quadsband0 text, quadsband1 text, quadsband2 text,
                significanceband0 real, significanceband1 real, significanceband2 real,
                sigb0Q0 real, sigb0Q1 real, sigb0Q2 real, sigb0Q3 real,
                sigb1Q0 real, sigb1Q1 real, sigb1Q2 real, sigb1Q3 real,
                sigb2Q0 real, sigb2Q1 real, sigb2Q2 real, sigb2Q3 real,
                rateb0Q0 real, rateb0Q1 real, rateb0Q2 real, rateb0Q3 real,
                rateb1Q0 real, rateb1Q1 real, rateb1Q2 real, rateb1Q3 real,
                rateb2Q0 real, rateb2Q1 real, rateb2Q2 real, rateb2Q3 real
                );
                """)
        cur.execute(""" CREATE UNIQUE INDEX IF NOT EXISTS peak_unique ON events (triggertime, binsize, method); """)

        cur.execute(""" 
                CREATE TABLE IF NOT EXISTS triggerevents (
                triggerid text PRIMARY KEY,
                triggertime real,
                events text,
                obsid text
                );
                """)

        cur.execute(""" 
                CREATE TABLE IF NOT EXISTS superevents (
                superid text PRIMARY KEY,
                triggertime real,
                triggers text,
                events text,
                obsid text,
                status text
                );
                """)	

        cur.execute("""CREATE TABLE IF NOT EXISTS cutoffs (obsidtxt text PRIMARY KEY, obsid text ,cz text, binning real, method text, cutb0Q0 real, cutb0Q1 real, cutb0Q2 real, cutb0Q3 real, cutb1Q0 real,cutb1Q1 real, cutb1Q2 real, cutb1Q3 real, cutb2Q0 real,cutb2Q1 real, cutb2Q2 real, cutb2Q3 real);""")

        #cur.execute(""" CREATE UNIQUE INDEX IF NOT EXISTS peak_unique ON superevents (triggertime, method); """)

def add_triggers(mdb,dirname):
        cur = mdb.cursor()
        cur.execute("""
                SELECT triggertime, GROUP_CONCAT(eventid), obsid
                FROM events WHERE obsid = '"""+dirname+"""' GROUP BY triggertime ORDER BY triggertime
                ; """)
        triggers = cur.fetchall()
        for trig in triggers:
                trigevt = ['T'+str(trig[0]),trig[0],trig[1],trig[2]]
                cur.execute("""
                        INSERT OR IGNORE INTO triggerevents (triggerid, triggertime, events, obsid)
                        VALUES (?,?,?,?) """, trigevt)

def group_grb(trigger_times, group_time=100):
        """
        trigger_times is a numpy array with times of triggers.
        All triggers separated by <= group_time are considered a single GRB
        The return should be a list of lists containing triggers that belong to a single GRB.
        Example: trigger_times = np.array([100., 190., 250., 500.])
                                group_time = 100
        returns: [[100., 190., 250], [500.]]
        """

        assert type(trigger_times) is np.ndarray, "This is not a numpy array!"

        if len(trigger_times) == 1:
                return [[trigger_times[0]]]

        trigger_times = np.sort(trigger_times)
        deltas = trigger_times[1:] - trigger_times[:-1]
        boundaries = 1 + np.where(deltas > group_time)[0]
        boundaries = np.concatenate([[0],boundaries])
        boundaries = np.concatenate([boundaries,[len(trigger_times)]])
        #boundaries = [0, *boundaries, len(trigger_times)]
        #print boundaries
        # *boundaries expands the array into individual elements.
        # We pad the list with positions of start and end of the array
        return_list = []
        for i in range(len(boundaries)-1):
                return_list.append(trigger_times[boundaries[i]:boundaries[i+1]].tolist())

        return return_list

def add_superevents(mdb,dirname):
        trigmap = {'triggertime':1,'triggerid':0,'events':2,'obsid':3}
        cur = mdb.cursor()
        cur.execute("""SELECT * FROM triggerevents WHERE obsid = '"""+dirname+"""'; """)
        triggers = np.array(cur.fetchall())
        if(len(triggers)==0):
                return 0
        trigtimes = np.array(triggers[:,trigmap['triggertime']])
        trigtimes = trigtimes.astype(float)
        grouped_trigtimes = group_grb(trigtimes) ### Grouping peaks within 100s of each other
        print("grouped_trigtimes", grouped_trigtimes)
        for gt in grouped_trigtimes:
                sevt = ['S'+str(gt[0]),gt[0]]
                triggerids,eventids = [],[]
                for tt in gt:
                        ttind = np.where(trigtimes==tt)[0][0]
                        triggerids.append(triggers[ttind,trigmap['triggerid']])
                        eventids.append(triggers[ttind,trigmap['events']])
                sevt.append(','.join(str(f) for f in triggerids))
                sevt.append(','.join(str(f) for f in eventids))
                sevt.append(dirname)
                cur.execute(""" 
                        INSERT OR IGNORE INTO superevents (superid, triggertime, triggers, events, obsid)
                        VALUES (?,?,?,?,?)""", sevt)

def check_and_add_header(directory):
        all_bclivetime = sorted(glob.glob(directory+'/czti/orbit/*/modeM0/*bc_livetime.fits'))
        for ltfile in all_bclivetime:
                hdul = fits.open(ltfile)
                hdr = hdul[0].header
                if('LV_BINSIZE' not in hdr):
                        print("Header Keyword Missing")
                        hdr['LV_BINSIZE'] = 1.0
                        hdul.writeto(ltfile,overwrite=True)
                        print("Missing Header Keyword Added")
                else:
                        hdul.close()
                        continue

################################################ MAIN CODE ###########################################################

#adds header for all files present in the data/level2 , if absent.

# processed = open('/home/czti/grb_search/old_proc_obsids.txt','r').readlines()
queue = sorted(glob.glob('/home/czti/grb_search/data/level2/*'))
if(queue != []):
        for directory in queue:
                dirname = os.path.basename(directory)
                check_and_add_header(directory)
        
subdir = search_dir()
try:
        parser = makeparser()
        args = parser.parse_args()
        args,infolders,direcs = process_input(args)
        
except:
        print('args', args.directories, infolders)
        print('Choose runs from the given directories : \n')
        print(subdir)
        raise SystemExit

for d,directory in enumerate(direcs):
        ## Initialize motherload
        mdb = sqlite3.connect('/home/czti/grb_search/motherload')
        create_tables(mdb)
        bsl = sqlite3.connect('/home/czti/grb_search/black_sheep')
        create_tables(bsl)
        dirname = os.path.basename(os.path.dirname(directory))
        print("----------------------------------------------")
        print("Processing directory "+dirname+" with orbits :")
        for oname in infolders[d]:
                print(os.path.basename(oname))
        print("----------------------------------------------")
        ##Check if corresponding local_level2 directory exists, if not create one
        all_outpaths = make_outputdir(dirname,infolders[d])
        print('AllOutPaths - ',all_outpaths)
        orbits,outpaths = [],[]
        ##Run pipeline on all orbits and select orbits which have full data
        try:
                for j in range(len(infolders[d])):
                        orbit = infolders[d][j]
                        outpath = all_outpaths[j]
                        
                        outbase = os.path.basename(infolders[d][j])
                        ## Generates names for all energy and time binnings 
                        quad_lcs = pipeline_run(args.pipeline, orbit, outpath, outbase, args.tbin, glob.glob('/home/czti/grb_search/mkfThresholds_transients.txt')[0], args.level)
                        
                        if(len(glob.glob(outpath+'/*.lc')) >= 36):
                                orbits.append(orbit)
                                outpaths.append(outpath)
        except Exception as e:
                print(f"Error: {e}")
                sys.exit(1)
        #######log rejected orbits
        ## Generate detrended czti and veto lcs
        orbitinfo, comb_startbins, comb_stopbins, comb_veto_startbins, comb_veto_stopbins, saa_start, saa_end = make_lightcurves.make_detrended_lc(orbits, outpaths, args, dirname)
        print("SAA Start:", saa_start,"SAA End:", saa_end)
        ## Run using cumulative fraction, nsigma, topN on czti
        numgrb_cumsum = algorithms.grb_search(mdb, bsl, args, outpaths, orbitinfo, comb_startbins, comb_stopbins, dirname, 'cumsum', saa_start, saa_end)
        numgrb_nsigma = algorithms.grb_search(mdb, bsl, args, outpaths, orbitinfo, comb_startbins, comb_stopbins, dirname, 'nsigma', saa_start, saa_end)
        numgrb_topN = algorithms.topN_search(mdb, bsl, args, outpaths, orbitinfo, comb_startbins, comb_stopbins, dirname, saa_start, saa_end)
        numgrb_sumt = algorithms.sumt_search(mdb, bsl, args, outpaths, orbitinfo, comb_startbins, comb_stopbins, dirname, saa_start, saa_end)

        ## Run using cumulative fraction, nsigma, topN on veto
        numgrb_veto_cumsum = algorithms.grb_veto_search(mdb, bsl, args, outpaths, orbitinfo, comb_veto_startbins, comb_veto_stopbins, dirname, 'cumsum', saa_start, saa_end)
        numgrb_veto_nsigma = algorithms.grb_veto_search(mdb, bsl, args, outpaths, orbitinfo, comb_veto_startbins, comb_veto_stopbins, dirname, 'nsigma', saa_start, saa_end)
        numgrb_veto_topN = algorithms.topN_veto_search(mdb, bsl, args, outpaths, orbitinfo, comb_veto_startbins, comb_veto_stopbins ,dirname, saa_start, saa_end)
        numgrb_veto_sumt = algorithms.sumt_veto_search(mdb, bsl, args, outpaths, orbitinfo, comb_veto_startbins, comb_veto_stopbins, dirname, saa_start, saa_end)

        #### update triggerevents table
        add_triggers(mdb,dirname)
        add_triggers(bsl,dirname)
        #### update superevents table
        add_superevents(mdb,dirname)
        mdb.commit()
        add_superevents(bsl,dirname)
        bsl.commit()
        ##plotting
        if(args.plotflag):
                all_plot.plot_and_stats_superevent(mdb, dirname, args)
                all_plot.plot_and_stats_superevent(mdb, dirname, args, saa_plots=True)	

        if(args.moveandremove):
                pass
                # #subprocess.call('mv /home/czti/grb_search/data/level2/'+dirname+' /mnt/nas_czti/czti/level2/', shell=True)
                # lc_files = glob.glob('/home/czti/grb_search/data/local_level2/'+dirname+'/czti/orbit/*/*.lc')
                # detrended_files_combined = glob.glob('/home/czti/grb_search/data/local_level2/'+dirname+'/czti/*detrended.lc')
                        
                # #for f in lc_files:
                # #        subprocess.call('rm '+f,shell=True)
                #         #print("removing detrended")
                # for f in detrended_files_combined:
                #         subprocess.call('rm '+f,shell=True)
                #         #print("removing detrended")
                # gti_file = glob.glob('/home/czti/grb_search/data/local_level2/'+dirname+'/czti/orbit/*/*.gti')                
                # for f in gti_file:
                #         subprocess.call('rm '+f,shell=True)
                #         #print("removing detrended")

                # #fits_file = glob.glob('/home/czti/grb_search/data/local_level2/'+dirname+'/czti/orbit/*/*badpix.fits')                        
                # #for f in fits_file:
                # #        subprocess.call('rm '+f,shell=True)
                # #        #print("removing fits")

                # evt_file = glob.glob('/home/czti/grb_search/data/local_level2/'+dirname+'/czti/orbit/*/*.evt')                        
                # for f in evt_file:
                #         if f[-5:]!='n.evt':
                #                 subprocess.call('rm '+f,shell=True)

        mdb.close()
        bsl.close()


