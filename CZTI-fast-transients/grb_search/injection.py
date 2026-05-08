# import numpy as np
# import matplotlib.pyplot as plt
# from astropy.io import fits
# from scipy.stats import moment
# from matplotlib.backends.backend_pdf import PdfPages
# import glob, os
# import subprocess
# import argparse
# from scipy.optimize import curve_fit
# import pandas as pd
# from astropy.table import Table, setdiff, vstack
# import time
# from astropy.stats import sigma_clip, sigma_clipped_stats

# #259656600
# def makeparser():
#     parser = argparse.ArgumentParser()
#     parser.add_argument('template', type=str)
#     parser.add_argument('directory', type=str)
#     parser.add_argument('orbit', type=str)
#     parser.add_argument('dest_time', type=float)
#     return parser

# def make_orbits(obsid, orbit):
#     basedir = glob.glob('data/level2/' + obsid + '/czti/orbit')[0]
#     mkf = glob.glob(basedir + '/' + orbit + '/*.mkf')[0]
#     mkf_base = os.path.basename(mkf)
#     bcevt = glob.glob(basedir + '/' + orbit + '/modeM0/*bc.evt')[0]
#     bcevt_base = os.path.basename(bcevt)
#     livetime = glob.glob(basedir + '/' + orbit + '/modeM0/*bc_livetime.fits')[0]
#     livetime_base = os.path.basename(livetime)
#     #bunchfile = glob.glob(basedir + '/' + orbit + '/modeM0/*bc_bunch.fits')[0]
#     #bunch_base = os.path.basename(bunchfile)
#     #gti = glob.glob(basedir + '/' + orbit + '/modeM0/*.gti')[0]
#     #gti_base = os.path.basename(gti)
#     scales = [10, 8, 7.5, 5, 2.5, 1.5]
#     for i in scales:
#         os.mkdir(basedir + '/' + orbit[:-4] + str(i) + '_' + orbit[-4:])
#         dirname = basedir + '/' + orbit[:-4] + str(i) + '_' + orbit[-4:]
#         os.mkdir(dirname + '/modeM0')
#         m0_path = dirname + '/modeM0'
#         subprocess.call('cp ' + bcevt + ' ' + m0_path + '/' + bcevt_base.replace(orbit[:-5], orbit[:-5] + '_' + str(5) + '_'),
#                          shell = True)
#         subprocess.call('cp ' + livetime + ' ' + m0_path + '/' + livetime_base.replace(orbit[:-5], orbit[:-5] + '_' + str(5) + '_'),
#                          shell = True)
#         #subprocess.call('cp ' + bunchfile + ' ' + m0_path + '/' + bunch_base.replace(orbit[:-5], orbit[:-5] + '_' + str(5) + '_'),
#                     #shell = True)
#         #subprocess.call('cp ' + gti + ' ' + m0_path + '/' + gti_base.replace(orbit[:-5], orbit[:-5] + '_' + str(5) + '_'),
#             #shell = True)
#         subprocess.call('cp ' + mkf + ' ' + dirname + '/' + mkf_base.replace(orbit[:-5], orbit[:-5] + '_' + str(5) + '_'),
#                          shell = True)

# parser = makeparser()
# args = parser.parse_args()
# template, obsid, orbit, dest_time = args.template, args.directory, args.orbit, args.dest_time

# make_orbits(obsid, orbit)

# trigger_time = 259638865
# t90 = 14

# grb_window = 2*t90
# grb_start = trigger_time - grb_window/2
# grb_end = trigger_time + grb_window/2

# pre_grb_start = grb_start - 100
# pre_grb_end = pre_grb_start + 50

# pre_buffer_start = pre_grb_end
# pre_buffer_end = grb_start

# post_buffer_start = grb_end
# post_buffer_end = grb_end + 50

# post_grb_start = post_buffer_end
# post_grb_end = post_grb_start + 50

# in_trigger_time = dest_time
# in_grb_start = in_trigger_time - grb_window/2
# in_grb_end = in_trigger_time + grb_window/2

# in_pre_grb_start = in_grb_start - 100
# in_pre_grb_end = in_pre_grb_start + 50

# in_pre_buffer_start = in_pre_grb_end
# in_pre_buffer_end = in_grb_start

# in_post_buffer_start = in_grb_end
# in_post_buffer_end = in_grb_end + 50

# in_post_grb_start = in_post_buffer_end
# in_post_grb_end = in_post_grb_start + 50

# def inject(obsid, orbit, template):
#     scales = [10, 8, 7.5, 5, 2.5, 1.5]
#     for scale in scales:
#         sc_orbit = orbit[:-4] + str(scale) + '_' + orbit[-4:]
#         print(orbit)
#         bcevt = glob.glob('data/level2/' + obsid + '/czti/orbit/' + sc_orbit + '/modeM0/*bc.evt')[0]
#         evt = fits.open(bcevt, mode = 'update')
#         grb = fits.open(template)
#         locs = ['pre_grb', 'grb', 'post_grb']
#         map = {'in_pre_grb_start': in_pre_grb_start, 'in_post_grb_start': in_post_grb_start, 'in_grb_start': in_grb_start, 'pre_grb_start': pre_grb_start, 'post_grb_start': post_grb_start, 'grb_start': grb_start, 'in_pre_grb_end': in_pre_grb_end, 'in_post_grb_end': in_post_grb_end, 'in_grb_end': in_grb_end, 'pre_grb_end': pre_grb_end, 'post_grb_end': post_grb_end, 'grb_end': grb_end}
#         for i in range(4):
#             for j in locs:
#                 scale = scale
#                 src = Table.read(grb['Q' + str(i)], format = 'fits')
#                 dest = Table.read(evt['Q' + str(i)], format = 'fits')
#                 print("original length = ", len(dest))

#                 del_idxs = np.where(np.logical_and((dest['Time'] > map['in_'+ j + '_start']), (dest['Time'] < map['in_'+ j + '_end'])))
#                 del_idxs = np.random.choice(del_idxs[0], int(len(del_idxs[0])/scale), replace = False)
#                 print("deleted = ", len(del_idxs))
#                 dest.remove_rows(del_idxs)
            
#                 ins_idxs = np.where(np.logical_and((src['Time'] > map[j + '_start']), (src['Time'] < map[j + '_end'])))
#                 ins_idxs = np.random.choice(ins_idxs[0], int(len(ins_idxs[0])/scale), replace = False)
#                 print("inserted = ", len(ins_idxs))

#                 ins_elements = src[ins_idxs]
#                 ins_elements['Time'] = ins_elements['Time'] - map[j + '_start'] + map['in_' + j + '_start'] 
#                 injected_table = vstack([dest, ins_elements])
#                 injected_table.sort(['Time'])
#                 print("injected table = ",len(injected_table))
#                 hdu = fits.BinTableHDU(injected_table)
#                 evt['Q'+str(i)] = hdu
#         evt.close()

# inject(obsid, orbit, template)

# def gaus(x, mu, sig):
#     return 1/(np.sqrt(2*np.pi)*sig)*np.exp(-0.5*((x-mu)/sig)**2)

# idx = [[0,1],[2,3]]

# def make_plot(hist, bins, bin_size, suptitle, plot, pdf):
#     fig, axes = plt.subplots(2,2)
#     for i in range(2):
#         for j in range(2):
#             if plot == "hist":
#                 cur_hist_1 = hist[0][idx[i][j]]
#                 cur_hist_2 = hist[1][idx[i][j]]
#                 out_1 = sigma_clip(cur_hist_1, sigma = 2, maxiters = 5) 
#                 out_2 = sigma_clip(cur_hist_2, sigma = 2, maxiters = 5)
#                 cur_hist_1 = out_1.data[~out_1.mask]
#                 cur_hist_2 = out_2.data[~out_2.mask]
#                 cur_bins_1 = np.arange(np.min(cur_hist_1),
#                                         np.max(cur_hist_1), 
#                                         5)
#                 cur_bins_2 = np.arange(np.min(cur_hist_2),
#                                         np.max(cur_hist_2), 
#                                         5)
#                 # print(cur_hist_1)
#                 # print(cur_hist_2)
#                 # m1, me1, dev1 = sigma_clipped_stats(cur_hist_1, sigma = 2, maxiters = 5)
#                 # m2, me2, dev2 = sigma_clipped_stats(cur_hist_1, sigma = 2, maxiters = 5)
#                 # print(m1, me1, dev1, m2, me2, dev2)
#                 y_1, x_1, _1 = axes[i,j].hist(cur_hist_1, cur_bins_1, bin_size, edgecolor = 'black', 
#                                                 alpha = 0.3, label = 'pre')
#                 y_2, x_2, _2 = axes[i,j].hist(cur_hist_2, cur_bins_2, bin_size, edgecolor = 'black', 
#                                                 alpha = 0.3, label = 'post')
#                 scale_1 = 2#y_1.max()
#                 scale_2 = 2#y_2.max()
#                 mu_1, sig_1 = np.mean(cur_hist_1), np.sqrt(moment(cur_hist_1, 2))
#                 mu_2, sig_2 = np.mean(cur_hist_2), np.sqrt(moment(cur_hist_2, 2))
#                 axes[i, j].plot(cur_bins_1, np.sqrt(2*np.pi)*sig_1*
#                                 scale_1*gaus(cur_bins_1, mu_1, sig_1))
#                 axes[i, j].plot(cur_bins_2, np.sqrt(2*np.pi)*sig_2*
#                                 scale_2*gaus(cur_bins_2, mu_2, sig_2))
#                 axes[i,j].plot([], [], 'w-', label="Mean_1: "+str(mu_1))
#                 axes[i,j].plot([], [], 'w-', label="Std Dev_1: "+str(round(sig_1, 2)))
#                 axes[i,j].plot([], [], 'w-', label="Mean_2: "+str(mu_2))
#                 axes[i,j].plot([], [], 'w-', label="Std Dev_2: "+str(round(sig_2, 2)))
#                 axes[i,j].legend(handlelength=1, fontsize=7)
#                 axes[i,j].grid(alpha = 0.6)
#                 axes[i,j].set_title('Quad '+str(idx[i][j]))
#                 axes[i,j].set_xlabel("Counts")
#                 #axes[i,j].set_xlim((150,250))
#                 plt.tight_layout()
#                 plt.suptitle(suptitle)

#             elif plot == "plot":
#                 cur_y_1 = hist[0][idx[i][j]]
#                 cur_x_1 = bins[0][idx[i][j]][:-1]
#                 cur_y_2 = hist[1][idx[i][j]]
#                 cur_x_2 = bins[1][idx[i][j]][:-1]
#                 axes[i,j].plot(cur_x_1, cur_y_1, color = 'orange', alpha = 0.5, label = 'pre')
#                 axes[i,j].plot(cur_x_2, cur_y_2, color = 'blue', alpha = 0.5, label = 'post')            
#                 axes[i,j].legend(handlelength=1, fontsize=7)
#                 axes[i,j].grid(alpha = 0.6)
#                 axes[i,j].set_title('Quad '+str(idx[i][j]))
#                 axes[i,j].set_xlabel("Counts")
#                 #axes[i,j].set_xlim((100,300))
#                 plt.tight_layout()
#                 plt.suptitle(suptitle)
#     pdf.savefig()

# scales = [10, 8, 7.5, 5, 2.5, 1.5]
# for i in scales:
#     og = glob.glob('data/level2/' + obsid + '/czti/orbit/' + orbit + '/modeM0/*bc.evt')[0]
#     in_path = glob.glob('data/level2/' + obsid + '/czti/orbit/' + orbit[:-4] + str(i) + '_' + orbit[-4:] + '/modeM0/*bc.evt')[0]
#     path = template
#     evt = fits.open(path)
#     in_evt = fits.open(in_path)
#     og_evt = fits.open(og)

#     og_quad_times = np.array([og_evt['Q0'].data['Time'], og_evt['Q1'].data['Time'], 
#                     og_evt['Q2'].data['Time'], og_evt['Q3'].data['Time']], 
#                     dtype = 'object')

#     quad_times = np.array([evt['Q0'].data['Time'], evt['Q1'].data['Time'], 
#                         evt['Q2'].data['Time'], evt['Q3'].data['Time']], 
#                         dtype = 'object')

#     in_quad_times = np.array([in_evt['Q0'].data['Time'], in_evt['Q1'].data['Time'], 
#                         in_evt['Q2'].data['Time'], in_evt['Q3'].data['Time']], 
#                         dtype = 'object')

#     #Vectorised selection function
#     def sel(array, start, stop):
#         array = np.array(array)
#         return array[(array>start)&(array<stop)]

#     vec_sel = np.vectorize(sel, otypes = [np.ndarray])

#     #Vectorized histogram function
#     def hist(array, start, stop):
#         array = np.array(array)
#         binsize = 1
#         bins = np.arange(start, stop+binsize, binsize)
#         return np.histogram(array, bins)

#     vec_hist = np.vectorize(hist, otypes = [np.ndarray, np.ndarray])

#     #Counts
#     pre_grb = vec_sel(og_quad_times, in_pre_grb_start, in_pre_grb_end)
#     in_pre_grb = vec_sel(in_quad_times, in_pre_grb_start, in_pre_grb_end)
#     grb_src = vec_sel(quad_times, grb_start, grb_end)
#     grb_dest = vec_sel(og_quad_times, in_grb_start, in_grb_end)
#     in_grb = vec_sel(in_quad_times, in_grb_start, in_grb_end)
#     post_grb = vec_sel(og_quad_times, in_post_grb_start, in_post_grb_end)
#     in_post_grb = vec_sel(in_quad_times, in_post_grb_start, in_post_grb_end)

#     #Histograms
#     pre_hist, pre_bin_edges = vec_hist(pre_grb, in_pre_grb_start, in_pre_grb_end)
#     in_pre_hist, in_pre_bin_edges = vec_hist(in_pre_grb, in_pre_grb_start, in_pre_grb_end)
#     grb_src_hist, grb_src_edges = vec_hist(grb_src, grb_start, grb_end)
#     grb_dest_hist, grb_dest_edges = vec_hist(grb_dest, in_grb_start, in_grb_end)
#     in_grb_hist, in_grb_bin_edges = vec_hist(in_grb, in_grb_start, in_grb_end)
#     post_hist, post_bin_edges = vec_hist(post_grb, in_post_grb_start, in_post_grb_end)
#     in_post_hist, in_post_bin_edges = vec_hist(in_post_grb, in_post_grb_start, in_post_grb_end)

#     hist_binsize = 5
#     with PdfPages('plots/' + orbit[:-4] + str(i) + '_' + orbit[-4:] + '.pdf') as pdf:
#         make_plot([pre_hist, in_pre_hist], [pre_bin_edges,in_pre_bin_edges], 
#                     hist_binsize, "Pre-GRB Histograms", "hist", pdf)

#         make_plot([pre_hist, in_pre_hist], [pre_bin_edges, in_pre_bin_edges], 
#                     hist_binsize, "Pre-GRB Lightcurves", "plot", pdf)

#         make_plot([grb_dest_hist, in_grb_hist], [grb_dest_edges, in_grb_bin_edges], 
#                     hist_binsize, "GRB Lightcurves", "plot", pdf)

#         make_plot([post_hist, in_post_hist], [post_bin_edges, in_post_bin_edges], 
#                     hist_binsize,"Post-GRB Histograms", "hist", pdf)

#         make_plot([post_hist, in_post_hist], [post_bin_edges, in_post_bin_edges], 
#                 hist_binsize,"Post-GRB Lightcurves", "plot", pdf)

import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits
from scipy.stats import moment
from matplotlib.backends.backend_pdf import PdfPages
import glob, os
import subprocess
import argparse
from scipy.optimize import curve_fit
import pandas as pd
from astropy.table import Table, setdiff, vstack
import time
from astropy.stats import sigma_clip, sigma_clipped_stats

#259656600
def makeparser():
    '''
    Take in the following arguments: 
    1. template - the evt file of the GRB to be injected 
    (don't include home directory of template in argument)
    2. directory - obsid of the destination
    3. orbit - orbit of destination (with _V1.0)
    4. dest_time - timestamp in the destination file where injection has to be done
    '''
    parser = argparse.ArgumentParser()
    parser.add_argument('template', type=str)
    parser.add_argument('directory', type=str)
    parser.add_argument('orbit', type=str)
    parser.add_argument('dest_time', type=float)
    return parser

def make_orbits(obsid, orbit):
    '''
    Create directories where injected evt file and other necessary
    files (mkf, livetime, bunchfile, gti) will be stored
    '''
    #basedir contains the original destination file
    basedir = glob.glob('data/level2/' + obsid + '/czti/orbit')[0]

    #Locating mkf, bcevt, livetime, bunchfile and gti
    mkf = glob.glob(basedir + '/' + orbit + '/*.mkf')[0]
    mkf_base = os.path.basename(mkf)
    bcevt = glob.glob(basedir + '/' + orbit + '/modeM0/*bc.evt')[0]
    bcevt_base = os.path.basename(bcevt)
    livetime = glob.glob(basedir + '/' + orbit + '/modeM0/*bc_livetime.fits')[0]
    livetime_base = os.path.basename(livetime)
    #bunchfile = glob.glob(basedir + '/' + orbit + '/modeM0/*bc_bunch.fits')[0]
    #bunch_base = os.path.basename(bunchfile)
    #gti = glob.glob(basedir + '/' + orbit + '/modeM0/*.gti')[0]
    #gti_base = os.path.basename(gti)

    #injection scalings
    scales = [10, 8, 7.5, 5, 2.5, 1.5, 1]

    for i in scales:
        #The created directories will have orbit name of the form orbit_scaling_V1.0
        dirname = basedir + '/' + orbit[:-4] + str(i) + '_' + orbit[-4:]
        m0_path = dirname + '/modeM0'
        os.mkdir(dirname)
        os.mkdir(m0_path)
        
        #Copying the original destination files into each orbit using subprocess
        subprocess.call('cp ' + bcevt + ' ' + m0_path + '/' + bcevt_base.replace(orbit[:-5], orbit[:-5] + '_' + str(5) + '_'),
                         shell = True)
        subprocess.call('cp ' + livetime + ' ' + m0_path + '/' + livetime_base.replace(orbit[:-5], orbit[:-5] + '_' + str(5) + '_'),
                         shell = True)
        #subprocess.call('cp ' + bunchfile + ' ' + m0_path + '/' + bunch_base.replace(orbit[:-5], orbit[:-5] + '_' + str(5) + '_'),
        #            shell = True)
        #subprocess.call('cp ' + gti + ' ' + m0_path + '/' + gti_base.replace(orbit[:-5], orbit[:-5] + '_' + str(5) + '_'),
        #    shell = True)
        subprocess.call('cp ' + mkf + ' ' + dirname + '/' + mkf_base.replace(orbit[:-5], orbit[:-5] + '_' + str(5) + '_'),
                         shell = True)

def make_t90_orbits(triggertime, scaling):
    '''
    Create triggertime_scaling orbits in T90 directory 
    '''
    print(scaling)
    for scale in scaling:
        os.mkdir('T90/' + str(triggertime) + '_' + str(scale))

parser = makeparser()
args = parser.parse_args()
template, obsid, orbit, dest_time = args.template, args.directory, args.orbit, args.dest_time
template = glob.glob('templates/'+template)[0]
template_basename = os.path.basename(template)
trigger_time, t90 = int(template_basename.split('_')[0]), int(template_basename.split('_')[1].replace('.evt', ''))

make_orbits(obsid, orbit)

#trigger_time = 259638865
#t90 = 14

#triggertime should be roughly around peak time
grb_window = 2*t90
grb_start = trigger_time - grb_window/2
grb_end = trigger_time + grb_window/2

pre_grb_start = grb_start - 100
pre_grb_end = pre_grb_start + 50

pre_buffer_start = pre_grb_end
pre_buffer_end = grb_start

post_buffer_start = grb_end
post_buffer_end = grb_end + 50

post_grb_start = post_buffer_end
post_grb_end = post_grb_start + 50

in_trigger_time = dest_time
in_grb_start = in_trigger_time - grb_window/2
in_grb_end = in_trigger_time + grb_window/2

in_pre_grb_start = in_grb_start - 100
in_pre_grb_end = in_pre_grb_start + 50

in_pre_buffer_start = in_pre_grb_end
in_pre_buffer_end = in_grb_start

in_post_buffer_start = in_grb_end
in_post_buffer_end = in_grb_end + 50

in_post_grb_start = in_post_buffer_end
in_post_grb_end = in_post_grb_start + 50

def inject(obsid, orbit, template):
    scales = [10, 8, 7.5, 5, 2.5, 1.5, 1]
    for scale in scales:
        sc_orbit = orbit[:-4] + str(scale) + '_' + orbit[-4:]
        print(orbit)
        bcevt = glob.glob('data/level2/' + obsid + '/czti/orbit/' + sc_orbit + '/modeM0/*bc.evt')[0]
        evt = fits.open(bcevt, mode = 'update')
        header = fits.getheader(bcevt)
        grb = fits.open(template)
        locs = ['pre_grb', 'grb', 'post_grb']
        map = {'in_pre_grb_start': in_pre_grb_start, 'in_post_grb_start': in_post_grb_start, 'in_grb_start': in_grb_start, 'pre_grb_start': pre_grb_start, 'post_grb_start': post_grb_start, 'grb_start': grb_start, 'in_pre_grb_end': in_pre_grb_end, 'in_post_grb_end': in_post_grb_end, 'in_grb_end': in_grb_end, 'pre_grb_end': pre_grb_end, 'post_grb_end': post_grb_end, 'grb_end': grb_end}
        for i in range(4):
            for j in locs:
                scale = scale
                src = Table.read(grb['Q' + str(i)], format = 'fits')
                dest = Table.read(evt['Q' + str(i)], format = 'fits')
                print("original length = ", len(dest))

                del_idxs = np.where(np.logical_and((dest['Time'] > map['in_'+ j + '_start']), (dest['Time'] < map['in_'+ j + '_end'])))
                del_idxs = np.random.choice(del_idxs[0], int(len(del_idxs[0])/scale), replace = False)
                print("deleted = ", len(del_idxs))
                dest.remove_rows(del_idxs)
            
                ins_idxs = np.where(np.logical_and((src['Time'] > map[j + '_start']), (src['Time'] < map[j + '_end'])))
                ins_idxs = np.random.choice(ins_idxs[0], int(len(ins_idxs[0])/scale), replace = False)
                print("inserted = ", len(ins_idxs))

                ins_elements = src[ins_idxs]
                ins_elements['Time'] = ins_elements['Time'] - map[j + '_start'] + map['in_' + j + '_start'] 
                injected_table = vstack([dest, ins_elements], metadata_conflicts = 'silent')
                injected_table.sort(['Time'])
                print("injected table = ",len(injected_table))
                hdu = fits.BinTableHDU(data = injected_table, header = header)
                evt['Q'+str(i)] = hdu
        evt.close()

inject(obsid, orbit, template)

def gaus(x, mu, sig):
    return 1/(np.sqrt(2*np.pi)*sig)*np.exp(-0.5*((x-mu)/sig)**2)

idx = [[0,1],[2,3]]

def make_plot(hist, bins, bin_size, suptitle, plot, pdf):
    if plot == "combined":
        fig, axes = plt.subplots(1,1)
        l0 = len(hist[0][0])
        c_y_1, c_x_1, c_y_2, c_x_2 = np.zeros(l0), np.zeros(l0), np.zeros(l0), np.zeros(l0)
        for i in range(2):
            for j in range(2):
                c_y_1 += np.array(hist[0][idx[i][j]])
                c_x_1 = np.array(bins[0][idx[i][j]][:-1])
                c_y_2 += np.array(hist[1][idx[i][j]])
                c_x_2 = np.array(bins[1][idx[i][j]][:-1])
        axes.plot(c_x_1, c_y_1, color = 'orange', alpha = 0.5, label = 'pre')
        axes.plot(c_x_2, c_y_2, color = 'blue', alpha = 0.5, label = 'post')            
        axes.legend(handlelength=1, fontsize=7)
        axes.grid(alpha = 0.6)
        axes.set_ylabel("Counts")
        axes.set_xlabel("Time")
        axes.axvspan(in_pre_grb_start, in_pre_grb_end, 
                    color='green', alpha=0.35, transform=axes.get_xaxis_transform())
        axes.axvspan(in_grb_start, in_grb_end, 
                    color='orange', alpha=0.35, transform=axes.get_xaxis_transform())
        axes.axvspan(in_post_grb_start, in_post_grb_end, 
                    color='blue', alpha=0.35, transform=axes.get_xaxis_transform())
        plt.suptitle(suptitle)
        pdf.savefig()
        return 
    fig, axes = plt.subplots(2,2)
    for i in range(2):
        for j in range(2):
            if plot == "hist":
                cur_hist_1 = hist[0][idx[i][j]]
                cur_hist_2 = hist[1][idx[i][j]]
                out_1 = sigma_clip(cur_hist_1, sigma = 2, maxiters = 5) 
                out_2 = sigma_clip(cur_hist_2, sigma = 2, maxiters = 5)
                cur_hist_1 = out_1.data[~out_1.mask]
                cur_hist_2 = out_2.data[~out_2.mask]
                cur_bins_1 = np.arange(np.min(cur_hist_1),
                                        np.max(cur_hist_1), 
                                        5)
                cur_bins_2 = np.arange(np.min(cur_hist_2),
                                        np.max(cur_hist_2), 
                                        5)
                # print(cur_hist_1)
                # print(cur_hist_2)
                # m1, me1, dev1 = sigma_clipped_stats(cur_hist_1, sigma = 2, maxiters = 5)
                # m2, me2, dev2 = sigma_clipped_stats(cur_hist_1, sigma = 2, maxiters = 5)
                # print(m1, me1, dev1, m2, me2, dev2)
                y_1, x_1, _1 = axes[i,j].hist(cur_hist_1, cur_bins_1, bin_size, edgecolor = 'black', 
                                                alpha = 0.3, label = 'pre')
                y_2, x_2, _2 = axes[i,j].hist(cur_hist_2, cur_bins_2, bin_size, edgecolor = 'black', 
                                                alpha = 0.3, label = 'post')
                scale_1 = 2#y_1.max()
                scale_2 = 2#y_2.max()
                mu_1, sig_1 = np.mean(cur_hist_1), np.sqrt(moment(cur_hist_1, 2))
                mu_2, sig_2 = np.mean(cur_hist_2), np.sqrt(moment(cur_hist_2, 2))
                axes[i, j].plot(cur_bins_1, np.sqrt(2*np.pi)*sig_1*
                                scale_1*gaus(cur_bins_1, mu_1, sig_1))
                axes[i, j].plot(cur_bins_2, np.sqrt(2*np.pi)*sig_2*
                                scale_2*gaus(cur_bins_2, mu_2, sig_2))
                axes[i,j].plot([], [], 'w-', label="Mean_1: "+str(mu_1))
                axes[i,j].plot([], [], 'w-', label="Std Dev_1: "+str(round(sig_1, 2)))
                axes[i,j].plot([], [], 'w-', label="Mean_2: "+str(mu_2))
                axes[i,j].plot([], [], 'w-', label="Std Dev_2: "+str(round(sig_2, 2)))
                axes[i,j].legend(handlelength=1, fontsize=7)
                axes[i,j].grid(alpha = 0.6)
                axes[i,j].set_title('Quad '+str(idx[i][j]))
                axes[i,j].set_xlabel("Time")
                axes[i,j].set_ylabel("Counts")
                #axes[i,j].set_xlim((150,250))
                plt.tight_layout()
                plt.suptitle(suptitle)

            elif plot == "plot":
                cur_y_1 = hist[0][idx[i][j]]
                cur_x_1 = bins[0][idx[i][j]][:-1]
                cur_y_2 = hist[1][idx[i][j]]
                cur_x_2 = bins[1][idx[i][j]][:-1]
                axes[i,j].plot(cur_x_1, cur_y_1, color = 'orange', alpha = 0.5, label = 'pre')
                axes[i,j].plot(cur_x_2, cur_y_2, color = 'blue', alpha = 0.5, label = 'post')            
                axes[i,j].legend(handlelength=1, fontsize=7)
                axes[i,j].grid(alpha = 0.6)
                axes[i,j].set_title('Quad '+str(idx[i][j]))
                axes[i,j].set_xlabel("Time")
                axes[i,j].set_ylabel("Counts")
                #axes[i,j].set_xlim((100,300))
                plt.tight_layout()
                plt.suptitle(suptitle)
    pdf.savefig()

scales = [10, 8, 7.5, 5, 2.5, 1.5, 1]
make_t90_orbits(in_trigger_time, scales)
for i in scales:
    og = glob.glob('data/level2/' + obsid + '/czti/orbit/' + orbit + '/modeM0/*bc.evt')[0]
    in_path = glob.glob('data/level2/' + obsid + '/czti/orbit/' + orbit[:-4] + str(i) + '_' + orbit[-4:] + '/modeM0/*bc.evt')[0]
    path = template
    evt = fits.open(path)
    in_evt = fits.open(in_path)
    og_evt = fits.open(og)

    og_quad_times = np.array([og_evt['Q0'].data['Time'], og_evt['Q1'].data['Time'], 
                    og_evt['Q2'].data['Time'], og_evt['Q3'].data['Time']], 
                    dtype = 'object')

    quad_times = np.array([evt['Q0'].data['Time'], evt['Q1'].data['Time'], 
                        evt['Q2'].data['Time'], evt['Q3'].data['Time']], 
                        dtype = 'object')

    in_quad_times = np.array([in_evt['Q0'].data['Time'], in_evt['Q1'].data['Time'], 
                        in_evt['Q2'].data['Time'], in_evt['Q3'].data['Time']], 
                        dtype = 'object')

    #Vectorised selection function
    def sel(array, start, stop):
        array = np.array(array)
        return array[(array>start)&(array<stop)]

    vec_sel = np.vectorize(sel, otypes = [np.ndarray])

    #Vectorized histogram function
    def hist(array, start, stop):
        array = np.array(array)
        binsize = 1
        bins = np.arange(start, stop+binsize, binsize)
        return np.histogram(array, bins)

    vec_hist = np.vectorize(hist, otypes = [np.ndarray, np.ndarray])

    #Counts
    pre_grb = vec_sel(og_quad_times, in_pre_grb_start, in_pre_grb_end)
    in_pre_grb = vec_sel(in_quad_times, in_pre_grb_start, in_pre_grb_end)
    grb_src = vec_sel(quad_times, grb_start, grb_end)
    grb_dest = vec_sel(og_quad_times, in_grb_start, in_grb_end)
    in_grb = vec_sel(in_quad_times, in_grb_start, in_grb_end)
    post_grb = vec_sel(og_quad_times, in_post_grb_start, in_post_grb_end)
    in_post_grb = vec_sel(in_quad_times, in_post_grb_start, in_post_grb_end)
    combined = vec_sel(og_quad_times, in_pre_grb_start, in_post_grb_end)
    in_combined = vec_sel(in_quad_times, in_pre_grb_start, in_post_grb_end)

    #Histograms
    pre_hist, pre_bin_edges = vec_hist(pre_grb, in_pre_grb_start, in_pre_grb_end)
    in_pre_hist, in_pre_bin_edges = vec_hist(in_pre_grb, in_pre_grb_start, in_pre_grb_end)
    grb_src_hist, grb_src_edges = vec_hist(grb_src, grb_start, grb_end)
    grb_dest_hist, grb_dest_edges = vec_hist(grb_dest, in_grb_start, in_grb_end)
    in_grb_hist, in_grb_bin_edges = vec_hist(in_grb, in_grb_start, in_grb_end)
    post_hist, post_bin_edges = vec_hist(post_grb, in_post_grb_start, in_post_grb_end)
    in_post_hist, in_post_bin_edges = vec_hist(in_post_grb, in_post_grb_start, in_post_grb_end)
    combined_hist, combined_edges = vec_hist(combined, in_pre_grb_start, in_post_grb_end)
    in_combined_hist, in_combined_edges = vec_hist(in_combined, in_pre_grb_start, in_post_grb_end) 

    hist_binsize = 5
    with PdfPages('plots/' + orbit[:-4] + str(i) + '_' + orbit[-4:] + '.pdf') as pdf:
        make_plot([pre_hist, in_pre_hist], [pre_bin_edges,in_pre_bin_edges], 
                    hist_binsize, "Pre-GRB Histograms", "hist", pdf)

        make_plot([pre_hist, in_pre_hist], [pre_bin_edges, in_pre_bin_edges], 
                    hist_binsize, "Pre-GRB Lightcurves", "plot", pdf)

        make_plot([grb_dest_hist, in_grb_hist], [grb_dest_edges, in_grb_bin_edges], 
                    hist_binsize, "GRB Lightcurves", "plot", pdf)

        make_plot([post_hist, in_post_hist], [post_bin_edges, in_post_bin_edges], 
                    hist_binsize,"Post-GRB Histograms", "hist", pdf)

        make_plot([post_hist, in_post_hist], [post_bin_edges, in_post_bin_edges], 
                hist_binsize,"Post-GRB Lightcurves", "plot", pdf)

        make_plot([combined_hist, in_combined_hist], [combined_edges, in_combined_edges],
                hist_binsize, "Combined GRB Lightcurves", "plot", pdf)
        
        make_plot([combined_hist, in_combined_hist], [combined_edges, in_combined_edges],
                hist_binsize, "Combined GRB Lightcurves", "combined", pdf)