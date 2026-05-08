import argparse, glob, sqlite3, os, subprocess
from astropy.table import Table
import numpy as np
import plot
from astropy.io import fits 

def parse():
        parser = argparse.ArgumentParser()
        parser.add_argument('directories', help="Runs on which analysis needs to. Select from the given list. Default is none"
                                                , nargs='+',type=str)
        parser.add_argument("-b", "--tbin", help="Bin sizes for output lc. Default = [0.1, 1.0, 10.0]", action="append",
                                                type=float, default = [0.1,1.0,10.0])
        parser.add_argument('-pf','--plotflag', action='store_true')
        parser.add_argument('-mvrm','--moveandremove',action='store_false',help='specify this argument to disable moving and removing of data files')
        args = parser.parse_args()
        args.plotflag = True
        direcs = []
        for i in range(len(args.directories)):
                args.directories[i] = sorted(glob.glob('/home/czti/grb_search/data/local_level2/'+args.directories[i]))
                direcs = direcs + args.directories[i]
        for c_dir in range(len(direcs)):
                if(direcs[c_dir][-1] != '/'):
                        direcs[c_dir] = direcs[c_dir] + '/'
        args.directories = direcs
        return args

def write_stats_textfile(txtf, statfile, best_orbit, best_bin):
        if(float(best_bin) != 0.1):
                czti_best_stats = statfile[np.where(np.array(statfile['orbit']==str(best_orbit)) & np.array(statfile['binning size']==float(best_bin)) & np.array(statfile['lctype']=='czti'))[0][0]]
                veto_best_stats = statfile[np.where(np.array(statfile['orbit']==str(best_orbit)) & np.array(statfile['binning size']==float(best_bin)) & np.array(statfile['lctype']=='veto'))[0][0]]
        else:
                czti_best_stats = statfile[np.where(np.array(statfile['orbit']==str(best_orbit)) & np.array(statfile['binning size']==float(best_bin)) & np.array(statfile['lctype']=='czti'))[0][0]]
                veto_best_stats = statfile[np.where(np.array(statfile['orbit']==str(best_orbit)) & np.array(statfile['binning size']==1.0) & np.array(statfile['lctype']=='veto'))[0][0]]

        #print czti_best_stats
        #print veto_best_stats
        bg_czti = czti_best_stats['bg']
        bg_veto = veto_best_stats['bg']
        rate_czti = czti_best_stats['rate']
        rate_veto = veto_best_stats['rate']
        counts_czti = czti_best_stats['counts']
        counts_veto = veto_best_stats['counts']
        t90_czti = czti_best_stats['t90']
        t90_veto = veto_best_stats['t90']
        txtf.write('Background_rate_CZTI: '+str(np.round(bg_czti,0))+' | Background_rate_Veto: '+str(np.round(bg_veto,0))+' \n')
        txtf.write('Rate_abv_bg_CZTI: '+str(np.round(rate_czti,0))+' | Rate_abv_bg_Veto: '+str(np.round(rate_veto,0))+' \n')
        txtf.write('Total_counts_CZTI: '+str(np.round(counts_czti,0))+' | Total_counts_Veto: '+str(np.round(counts_veto,0))+' \n')
        txtf.write('T90_CZTI: '+str(np.round(t90_czti,0))+' | T90_Veto: '+str(np.round(t90_veto,0))+' \n')


def plot_and_stats_superevent(mdb, dirname, args, saa_plots = False):
        ## get superevents and make folder for each in pdffiles/ 
        # trigmap = {'id':0, 'time':1}
        cur = mdb.cursor()
        cur.execute(""" SELECT * FROM superevents WHERE obsid = '"""+dirname+"""'; """)
        grbs = cur.fetchall()
        for g_iter, grb in enumerate(grbs):
                #try:
                # if(glob.glob(grbdir+'/statfile.csv') != []):
                #         continue
                statfile = Table(names=['orbit','lctype','binning size','bg','rate','counts','t90'],dtype=['S12','S12','f8','f8','f8','f8','f8'])
                subevtids = grb[3].split(',')
                cur.execute(""" SELECT * FROM events WHERE eventid IN ('"""+"','".join(subevtids)+"""') ORDER BY triggertime; """)
                subevents = np.array(cur.fetchall())
                cur.execute(""" SELECT * FROM events WHERE eventid IN ('"""+"','".join(subevtids)+"""') AND eventid LIKE 'EZ%' ORDER BY triggertime; """)
                sub_czti_events = np.array(cur.fetchall())
                cur.execute(""" SELECT * FROM events WHERE eventid IN ('"""+"','".join(subevtids)+"""') AND eventid LIKE 'EV%' ORDER BY triggertime; """)
                sub_veto_events = np.array(cur.fetchall())
                # print('Subevtids', subevtids)
                # print('Subevents', subevents)
                orbits = np.unique(subevents[:,4])
                Error = 0
                for i, orbit in enumerate(orbits):
                        if len(glob.glob(f"/home/czti/grb_search/data/level2/{dirname}/czti/orbit/{orbit}"))==0:
                                print(f'No data present for orbit {orbit}')
                                np.delete(orbits, i)
                                Error = 1
                                continue
                if Error==1:
                        continue

                if saa_plots == True:
                        grbdir = "/home/czti/grb_search/interface/static/saa_rejects/"+str(grb[0])
                else:
                        grbdir = "/home/czti/grb_search/interface/static/pdffiles/"+str(grb[0])

                if(glob.glob(grbdir) == []):
                        subprocess.call(f'mkdir -p {grbdir}', shell=True)
                
                tt_start = min(subevents[:,1])
                tt_end = max(subevents[:,1])
                tmarks = np.unique(subevents[:,1])
                tmarks = np.array([tmarks[0],tmarks[-1]])
                preSAA = min(subevents[:,6])
                postSAA = min(subevents[:,7])
                txtf = open(grbdir+'/stats.txt','w')
                txtf.write('Trigger_Times: '+','.join(str(f) for f in tmarks)+' \n')
                txtf.write('Distance_from_SAA: '+str(preSAA)+' | Distance_to_SAA: '+str(postSAA)+' \n')
                print('All Plot - ', orbits)
                Error = 0
                for orbitname in orbits:
                        try:
                                print(f"\nTrying to plot for {orbitname} now for Superevent at {grb[0]} into the directory {grbdir}")
                                statfile = plot.plot_lcs(args.plotflag, statfile, grbdir, dirname, orbitname, tmarks, args.tbin, tt_start, tt_end)
                        except IndexError:
                                print('File not Found - Likely reason - already processed')
                                Error = 1
                                continue
                if Error==1:
                        print('Skipping this GRB/superevent')
                        continue
                #statfile = Table.read(grbdir+'/statfile.csv')
                # print(statfile)
                print('Calculating more stats for this Superevent')
                print("Number of cztisubevents : "+str(len(sub_czti_events))+" and number of vetosubevents : "+str(len(sub_veto_events)))

                if(len(sub_czti_events) == 0 and len(sub_veto_events) != 0):
                        try:
                                max_sig_event = sub_veto_events[np.argmax(sub_veto_events[:,12])]
                        except:
                                max_sig_event = sub_veto_events[np.argmin(sub_veto_events[:,2])]
                        best_bin = max_sig_event[2]
                        veto_quads = max_sig_event[9]
                        best_orbit = max_sig_event[4]
                        veto_bins = np.unique(sub_veto_events[:,2]).astype(str)
                        txtf.write('Best_Binning_Size: '+str(best_bin)+' \n')
                        txtf.write('CZTI_bins: None | Veto_bins: '+','.join(veto_bins)+' \n')
                        txtf.write('CZTI_quads: None | Veto_quads: '+veto_quads+' \n')
                        try:
                                txtf.write('CZTI_max_significance: None | Veto_max_significance: '+str(max_sig_event[12])+' \n')
                        except:
                                txtf.write('CZTI_max_significance: None | Veto_max_significance: None \n')
                        write_stats_textfile(txtf, statfile, best_orbit, best_bin)
                elif(len(sub_czti_events) != 0 and len(sub_veto_events) == 0):
                        try:
                                max_sig_event = sub_czti_events[np.argmax((sub_czti_events[:,12].astype(float)**2 + sub_czti_events[:,13].astype(float)**2 + sub_czti_events[:,14].astype(float)**2)**0.5)]
                        except:
                                max_sig_event = sub_czti_events[np.argmax(sub_czti_events[:,8])]
                        best_bin = max_sig_event[2]
                        czti_quads = np.unique((max_sig_event[9]+','+max_sig_event[10]+','+max_sig_event[11]).split(','))
                        czti_quads = czti_quads[czti_quads != '']
                        best_orbit = max_sig_event[4]
                        czti_bins = np.unique(sub_czti_events[:,2]).astype(str)
                        txtf.write('Best_Binning_Size: '+str(best_bin)+' \n')
                        txtf.write('CZTI_bins: '+','.join(czti_bins)+' | Veto_bins: None \n')
                        txtf.write('CZTI_quads: '+','.join(czti_quads)+' | Veto_quads: None \n')
                        try:
                                txtf.write('CZTI_max_significance: '+str((float(max_sig_event[12])**2+float(max_sig_event[13])**2+float(max_sig_event[14])**2)**0.5)+
                                                        ' | Veto_max_significance: None \n')
                        except:
                                txtf.write('CZTI_max_significance: None | Veto_max_significance: None \n')
                        write_stats_textfile(txtf, statfile, best_orbit, best_bin)
                else:
                        try:
                                max_sig_event_czti = sub_czti_events[np.argmax((sub_czti_events[:,12].astype(float)**2 + sub_czti_events[:,13].astype(float)**2 + sub_czti_events[:,14].astype(float)**2)**0.5)]
                                max_sig_event_veto = sub_veto_events[np.argmax(sub_veto_events[:,12].astype(float))]
                        except:
                                max_sig_event_czti = sub_czti_events[np.argmax(sub_czti_events[:,8])]
                                max_sig_event_veto = sub_veto_events[np.argmin(sub_veto_events[:,2])]
                        veto_quads = max_sig_event_veto[9]
                        czti_quads = np.unique((max_sig_event_czti[9]+','+max_sig_event_czti[10]+','+max_sig_event_czti[11]).split(','))
                        czti_quads = czti_quads[czti_quads != '']
                        veto_bins = np.unique(sub_veto_events[:,2]).astype(str)
                        czti_bins = np.unique(sub_czti_events[:,2]).astype(str)
                        best_bin = max_sig_event_czti[2]
                        best_orbit = max_sig_event_czti[4]
                        txtf.write('Best_Binning_Size: '+str(best_bin)+' \n')
                        txtf.write('CZTI_bins: '+','.join(czti_bins)+' | Veto_bins: '+','.join(veto_bins)+' \n')
                        txtf.write('CZTI_quads: '+','.join(czti_quads)+' | Veto_quads: '+veto_quads+' \n')
                        try:
                                sigc = str((float(max_sig_event_czti[12])**2+float(max_sig_event_czti[13])**2+float(max_sig_event_czti[14])**2)**0.5)
                        except:
                                sigc = ''
                        try:
                                sigv = str(max_sig_event_veto[12])
                        except:
                                sigv = ''
                        txtf.write('CZTI_max_significance: '+sigc+' | Veto_max_significance: '+sigv+' \n')
                        write_stats_textfile(txtf, statfile, best_orbit, best_bin)
                if not saa_plots:
                        kfkdb = sqlite3.connect('/home/czti/grb_search/all_gcn_kafka_alerts')
                        kfkcur = kfkdb.cursor()
                        kfkcur.execute(f"SELECT mission, astrosat_time, url from notices WHERE astrosat_time > {float(tt_start)-60} AND astrosat_time < {float(tt_end)+60};") # Give all notices within +- 60 seconds
                        notices = kfkcur.fetchall()
                        kfkdb.close()
                        txtf.write(f'Notices: {notices}\n')
                # except:
                #       print "Error in plotting of GRB : "+str(grb[0])+" . Please plot manually."


def main():
        args = parse()
        mdb = sqlite3.connect('/home/czti/grb_search/motherload')
        #print args.directories
                        
        for d, directory in enumerate(args.directories):
                dirname = os.path.basename(os.path.dirname(directory))
                # try:
                plot_and_stats_superevent(mdb, dirname, args)
                if(args.moveandremove):
                        pass
                        # print("NOT REMOVING ANYTHING")        
                        # subprocess.call('mv data/level2/'+dirname+' /mnt/nas_czti/czti/level2/', shell=True)
                        # lc_files = glob.glob('data/local_level2/'+dirname+'/czti/orbit/*/*.lc')
                        # detrended_files_combined = glob.glob('data/local_level2/'+dirname+'/czti/*detrended.lc')
                        
                        # for f in lc_files:
                        #       subprocess.call('rm '+f,shell=True)
                        #       #print("removing detrended")
                        # for f in detrended_files_combined:
                        #       subprocess.call('rm '+f,shell=True)
                        #       #print("removing detrended")
                        # gti_file = glob.glob('data/local_level2/'+dirname+'/czti/orbit/*/*.gti')                        
                        # for f in gti_file:
                        #       subprocess.call('rm '+f,shell=True)
                        #       #print("removing detrended")

                        # fits_file = glob.glob('data/local_level2/'+dirname+'/czti/orbit/*/*badpix.fits')                        
                        # for f in fits_file:
                        #       subprocess.call('rm '+f,shell=True)
                        #       #print("removing fits")

                        # evt_file = glob.glob('data/local_level2/'+dirname+'/czti/orbit/*/*.evt')                        
                        # for f in evt_file:
                        #       if f[-5:]!='n.evt':
                        #               subprocess.call('rm '+f,shell=True)
                        #               #print("removing event file")
                        #subprocess.call('fpack -table -D /home/czti/grb_search/data/local_level2/'+dirname+'/czti/orbit/*/*clean.evt',shell=True)
                        #subprocess.call('fpack -table -D /home/czti/grb_search/data/local_level2/'+dirname+'/czti/orbit/*/*quad.dblevt',shell=True)
                        #subprocess.call('fpack -table -D /home/czti/grb_search/data/local_level2/'+dirname+'/czti/orbit/*/*livetime.fits',shell=True)
                        #subprocess.call('mv data/local_level2/'+dirname+' /mnt/nas2_czti/czti/local_level2/', shell=True)
                # except:
                #       continue
        mdb.close()

        bsl = sqlite3.connect('/home/czti/grb_search/black_sheep')
        for d, directory in enumerate(args.directories):
                dirname = os.path.basename(os.path.dirname(directory))
                plot_and_stats_superevent(bsl, dirname, args, saa_plots = True)
                if(args.moveandremove):
                        pass
        bsl.close()

if __name__ == '__main__':
        main()
