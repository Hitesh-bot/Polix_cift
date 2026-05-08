from astropy.io import fits
import os.path
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from astropy.stats import sigma_clipped_stats, sigma_clip
from matplotlib.backends.backend_pdf import PdfPages

#------------------------------------------------------------------------
# Functions

def trend(time, a, b, c):
    """
    Given time series and some parameters, return the evaluated trend.
    """
    return a * time**2 + b * time + c


#------------------------------------------------------------------------
# Main code

def measure_t90(filename, plotfile, tmin, tmax, tran_start, tran_end, usequads, binsize):
    theplot = PdfPages(plotfile)
    quadnames = "".join([ ["A", "B", "C", "D"][quad] for quad in usequads ])
    suptitle = "Quad: {quadnames}, {binsize:0.2f}s binning, File:{filename}".format(quadnames=quadnames, binsize=binsize, filename=filename)

    d = None
    for quad in usequads:
        if d is None:
            d = fits.getdata(filename, quad+1)
        else:
            d = np.hstack((d, fits.getdata(filename, quad+1)))
    #d1 = fits.getdata(filename, 1)
    #d2 = fits.getdata(filename, 1)
    #d = np.hstack((d1, d2))
    #d = np.hstack((d1, d2, d3, d4))
    #d = np.copy(d2)

    d.sort(order='Time')
    select = (d['Time'] >= tmin) & (d['Time'] <= tmax)
    d = d[select]

    #tmin = min([min(d1['time']), min(d2['time'])])
    #tmax = max([max(d1['time']), max(d2['time'])])
    #tmin = np.min(d['Time'])
    #tmax = np.max(d['Time'])

    tbins = np.arange(tmin, tmax+binsize, binsize)
    tmid = 0.5 * (tbins[1:] + tbins[:-1])
    plotx = tmid - tmin
    mask = (tmid < tran_start) | (tmid > tran_end) # True for data points to include
    tranmask = np.copy(mask)

    plt.figure()
    lcurve, tbins = np.histogram(d['Time'], bins=tbins)
    plt.plot(tmid, lcurve, label="Data")

    p0 = [0, 0, np.median(lcurve[mask])]
    x = plotx[mask]
    popt, pcov = curve_fit(trend, x, lcurve[mask], p0)
    first_trend = trend(plotx, *popt)
    plt.plot(tmid, first_trend, label="Initial trend")

    ratio = lcurve/first_trend # Exclude GRB while calculating ratio for sigma-clipping anyway
    rat_clipped = sigma_clip(ratio[mask], sigma=3)
    # rat_clipped.mask is False for data points to include in final fit
    clipmask = np.repeat(True, len(tmid))
    clipmask[mask] = ~rat_clipped.mask
    mask[mask] = ~rat_clipped.mask

    p0 = [0, 0, np.median(lcurve[mask])]
    x = plotx[mask]
    popt, pcov = curve_fit(trend, x, lcurve[mask], p0)
    final_trend = trend(plotx, *popt)
    plt.plot(tmid, final_trend, label='Trend')
    plt.scatter(tmid[~tranmask], lcurve[~tranmask], marker='*', color='k', label='Transient')
    plt.scatter(tmid[~clipmask], lcurve[~clipmask], marker='o', color='r', label='Outliers')
    plt.legend(loc="upper left")
    plt.title("Actual data")
    plt.suptitle(suptitle)
    plt.axvspan(tran_start, tran_end, alpha=0.3, color='y')
    plt.xlim((tmin, tmax))
    theplot.savefig()

    plt.figure()
    plt.plot(tmid, ratio)
    plt.title("Ratio")
    plt.suptitle(suptitle)
    plt.scatter(tmid[~tranmask], ratio[~tranmask], marker='*', color='k', label='Transient')
    plt.scatter(tmid[~clipmask], ratio[~clipmask], marker='o', color='r', label='Outliers')
    plt.axhline(1, linestyle='dashed', color='k')
    plt.legend(loc="upper left")
    plt.axvspan(tran_start, tran_end, alpha=0.3, color='y')
    plt.xlim((tmin, tmax))
    theplot.savefig()

    plt.figure()
    detrend_lc = lcurve - final_trend
    plt.plot(tmid, detrend_lc)
    plt.title("Detrended LC")
    plt.suptitle(suptitle)
    plt.axvspan(tran_start, tran_end, alpha=0.3, color='y')
    plt.axhline(0, linestyle='dashed', color='k')
    plt.xlim((tmin, tmax))
    theplot.savefig()

    plt.figure()
    plt.title(r"T$_{90}$ measurement")
    plt.suptitle(suptitle)
    cs0 = np.cumsum(detrend_lc) / np.sum(detrend_lc)
    cs = np.cumsum(detrend_lc[clipmask]) / np.sum(detrend_lc[clipmask])

    if True:
        # Reject outliers in T90 calculation
        print "Rejecting sigma clip outliers"
        print "Total number of photons: ", np.sum(detrend_lc[clipmask])
        tclip = tmid[clipmask]
        #selclip = (tclip >= tran_start) & (tclip <= tran_end)
        selclip = tclip > 0
        t_trans = tclip[selclip]
        cs_trans = cs[selclip]
    else:
        # No outlier rejection
        print "Keeping sigma clip outliers"
        t_trans = tmid[~tranmask]
        cs_trans = cs[~tranmask]

    # Measure T90 in the transient region
    #cs_check = np.array([0.05, 0.95])
    #t_check = np.interp(cs_check, cs_trans, t_trans) ## Interpolation fails with mutliple intersections
    index_05 = np.max(np.where(cs_trans <= 0.05))
    t05 = np.interp(0.05, cs_trans[index_05:index_05+2], t_trans[index_05:index_05+2]) # Last element of range is not included
    index_95 = np.min(np.where(cs_trans >= 0.95))
    t95 = np.interp(0.95, cs_trans[index_95-1:index_95+1], t_trans[index_95-1:index_95+1]) # Last element of range is not included
    t90 = t95 - t05
    print "T90 is {t90:0.1f} for binsize {binsize:0.2f}".format(t90=t90, binsize=binsize)
    t90text = r"T$_{{90}}$ = {t90:0.2f}".format(t90=t90)

    plt.plot(tmid, cs0, label="Without outlier rejection")
    plt.plot(tmid[clipmask], cs, label="With outlier rejection")
    plt.axhline(0.05, color='gray', alpha=0.5)
    plt.axhline(0.95, color='gray', alpha=0.5)
    plt.axhline(0.00, color='k')
    plt.axhline(1.00, color='k')
    plt.axvline(t05, color='r', label=t90text)
    plt.axvline(t95, color='r')
    #plt.scatter(t_trans, cs_trans)
    plt.axvspan(tran_start, tran_end, alpha=0.3, color='y')
    plt.legend(loc="best")
    plt.xlim((tmin, tmax))
    theplot.savefig()

    theplot.close()
    print "Plots saved to ", plotfile


#------------------------------------------------------------------------

## GRB180919A
#filename = "AS1CZT_GRB170105A_quad_clean.evt"
#filename = "/data2/czti/special/GRB180919A/modeM0_up/AS1CZT_GRB180919A_quad_clean.evt"
#tmin = 275056546.4
#tmax = 275056606.4
#tran_start = 275056576.38
#tran_end   = 275056576.41999996
#usequads = [0, 1, 2, 3]
#binsize = 3.00
#for binsize in [0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.15, 0.20, 1.00]:
#    plotfile = "GRB180919A_t90_ABCD_bin{bins:0.3f}.pdf".format(bins=binsize)
#    measure_t90(filename, plotfile, tmin, tmax, tran_start, tran_end, usequads, binsize)

## GRB180919A
## web page: 0.49, new = 2.2-2.4, BAT 4.8, Fermi GBM 5.6
filename = "/data2/czti/special/GRB180919A/modeM0_up/AS1CZT_GRB180919A_quad_clean.evt"
plotfile = "GRB180919A_pnt01_t90.pdf"
tmin = 275056546.4
tmax =  275056606.4
tran_start =  275056576.38
tran_end   = 275056576.41999996
usequads = [0, 1, 2, 3]
binsize = 0.01
measure_t90(filename, plotfile, tmin, tmax, tran_start, tran_end, usequads, binsize)



## GRB170105A
#filename = "AS1CZT_GRB170105A_quad_clean.evt"
#filename = "AS1A02_005T01_9000000948_06884cztM0_level2_quad_clean_new.evt"
#tmin = 2.2129270e8
#tmax = 2.2129288e8
#tran_start = 2.2129284e8
#tran_end   = 2.21292867e8
#usequads = [0, 1, 2, 3]
#binsize = 3.00
#for binsize in [0.07, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.70, 1.00, 1.50, 2.00, 2.50, 3.00]:
#    plotfile = "GRB170105A_t90_ABCD_bin{bins:0.3f}.pdf".format(bins=binsize)
#    measure_t90(filename, plotfile, tmin, tmax, tran_start, tran_end, usequads, binsize)
# Using 2 quadrants 
# Binsize = 0.07, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.70, 1.00, 1.50, 2.00, 2.50, 3.00
# T90     = 14.2, 14.4, 14.7, 14.2, 14.4, 14.8, 14.5, 16.1, 17.0, 18.0, 18.0, 17.5, 21.0
# Using 4 quadrants
# Binsize = 0.05, 0.07, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.70, 1.00, 1.50, 2.00, 2.50, 3.00
# T90     =  7.8,  7.7, 15.7, 15.9,  8.0, 15.6, 16.0, 16.0,  9.8,  9.0, 18.0, 16.0, 17.5, 21.0



## GRB160709A
## web page: 0.49, new = 2.2-2.4, BAT 4.8, Fermi GBM 5.6
#filename = "/Users/varunb/local/czti/grbs/GRB160709A/modeM0_up/AS1CZT_GRB160709A_quad_clean.evt"
#plotfile = "GRB160709A_t90.pdf"
#tmin = 205789700.0
#tmax = 205789795.0
#tran_start = 205789740.0
#tran_end   = 205789750.0
#usequads = [0, 1, 2, 3]
#binsize = 0.01
#measure_t90(filename, plotfile, tmin, tmax, tran_start, tran_end, usequads, binsize)

## GRB160521B
## web page: 3, new = 5.4-5.8, GBM 2.8, Konus total 6.4
#filename = "/Users/varunb/local/czti/grbs/GRB160521B/modeM0_up/AS1CZT_GRB160521B_quad_clean.evt"
#tmin = 201518000.0
#tmax = 201518100.0
#tran_start = 201518035.0
#tran_end   = 201518050.0
#usequads = [0, 1, 2, 3]
#binsize = 0.05

## GRB160422A
## webpage: 12, new=9-9.5, GBM 12, Calet SGM 8.7
#filename = "/Users/varunb/local/czti/grbs/GRB160422A/modeM0_up/AS1CZT_GRB160422A_quad_clean.evt"
#tmin = 199022290.0
#tmax = 199022390.0
#tran_start = 199022335.0
#tran_end   = 199022360.0
#usequads = [0, 1, 2, 3]
#binsize = 3.0

