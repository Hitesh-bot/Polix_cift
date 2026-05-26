import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.stats import sigma_clip, sigma_clipped_stats
from scipy.optimize import curve_fit, OptimizeWarning
import warnings
from matplotlib.backends.backend_pdf import PdfPages
from astropy.table import Table
import logging

import plotly.graph_objects as go
from dash import Dash, dcc, html, Input, Output, State
import multiprocessing
import time as time_module
import os
import re

from astropy.utils.exceptions import AstropyWarning

# Suppress general RuntimeWarnings
warnings.filterwarnings("ignore", category=RuntimeWarning)

# Suppress NumPy warnings
np.seterr(all='ignore')

# Suppress all Astropy warnings
warnings.filterwarnings("ignore", category=AstropyWarning)

# For plotting
ticksize = 16
titlesize = 20
labelsize = 18
plt.rcParams['xtick.labelsize'] = ticksize
plt.rcParams['ytick.labelsize'] = ticksize

class T90:
    def __init__(self, triggertime: str, config: dict ):
        pass
    
    def select_interval_with_plotly(self, time, rate, trigger):
        selected_range = multiprocessing.Manager().dict()

        def run_dash(selected_range):
            app = Dash(__name__)
            app.layout = html.Div([
                html.H4("Select the GRB interval using the range slider below"),
                dcc.Graph(
                    id='lc-plot',
                    figure=go.Figure(
                        data=[go.Scatter(x=time, y=rate, mode='lines', name='Rate')],
                        layout=go.Layout(
                            title="GRB Light Curve",
                            xaxis=dict(title='Time', rangeslider=dict(visible=True), range=[min(time), max(time)]),
                            yaxis=dict(title='Rate')
                        )
                    )
                ),
                html.Div("Adjust the slider to set the interval, then click Submit.", style={'marginTop': '20px'}),
                html.Button("Submit Interval", id="submit-button", n_clicks=0),
                html.Div(id='submitted-output', style={'marginTop': '20px'})
            ])

            @app.callback(
                Output('submitted-output', 'children'),
                Input('submit-button', 'n_clicks'),
                State('lc-plot', 'relayoutData')
            )
            def submit(n_clicks, relayout_data):
                if n_clicks > 0 and relayout_data:
                    if 'xaxis.range[0]' in relayout_data and 'xaxis.range[1]' in relayout_data:
                        selected_range['tstart'] = float(relayout_data['xaxis.range[0]'])
                        selected_range['tstop'] = float(relayout_data['xaxis.range[1]'])
                        return "Interval submitted. You can now close this window."
                return ""

            def shutdown_check():
                while True:
                    time_module.sleep(0.5)
                    if 'tstart' in selected_range and 'tstop' in selected_range:
                        import os
                        os._exit(0)

            import threading
            threading.Thread(target=shutdown_check, daemon=True).start()
            app.run(debug=False, use_reloader=False, port=8050)

        # Launch Dash
        p = multiprocessing.Process(target=run_dash, args=(selected_range,))
        p.start()

        print("\nOpen http://127.0.0.1:8050 in your browser.")
        print("Use the range slider to select the GRB interval.")
        print("Click the 'Submit Interval' button when done.\n")

        while p.is_alive():
            time_module.sleep(0.5)

        if 'tstart' not in selected_range or 'tstop' not in selected_range:
            raise RuntimeError(" Interval not selected. Please try again.")

        return selected_range['tstart'], selected_range['tstop'] 
    

    # For plotting
    ticksize = 16
    titlesize = 20
    labelsize = 18
    plt.rcParams['xtick.labelsize'] = ticksize
    plt.rcParams['ytick.labelsize'] = ticksize
    
    def get_quad_data(self, filename, tmin, tmax):
        """
        Select trimmed light curve from .lc file
        """
        if "veto" in filename:
            tbl=Table.read(filename)
            this_r=np.array(tbl['orig_vetocts'])
            this_t=np.array(tbl['time'])
        else:
            data = fits.getdata(filename)
            this_t = data['time']
            this_r = data['rate']

        sel = (this_t<tmax) & (this_t>tmin)
        return this_t[sel], this_r[sel]

    def get_total_data(self, lc, quads, tmin, tmax):
        """
        Get total light curve from quadrants in quads
        """
    
        t = []
        r = []
        for quad in quads:
            if "veto" in lc:
                filename=f'{lc}_Q{quad}.fits'
            else:
                filename = f'{lc}_Q{quad}.lc'
            this_t, this_r = self.get_quad_data(filename, tmin, tmax)
            t.append(this_t)
            r.append(this_r)

        return t[0], np.sum(r, axis=0)

    def quadratic_trend(self, x, a, b, c):
        """
        Polynomial of Order 2 for fitting background.
        """
        return a*x**2 + b*x + c

    def interp_cumsum(self, tbins, cumsum, quantile, multi=0):
        """
        Uses linear interpolation to find the tbin where cumsum reaches quantile.
        
        Parameters
        ----------
        tbins : array (n,)
            bin centers (for a light curve this is time)
        cumsum : array (n,)
            Cumulative Distribution. Nominally between 0 and 1. Noise can change this slightly
        quantile : float
            Value between 0 and 1. 
        multi : int
            If multiple crossings exist, choose the first if multi == 0 and last if multi==-1
            Code may break if different values given
        
        Returns
        -------
        t_quantile : float
            bin (time) where cumsum reaches quantile
        """
        try:
            index = np.where(np.diff(np.sign(cumsum - quantile)))[0][multi]
            t_quantile = np.interp(quantile, cumsum[index:index+2], tbins[index:index+2])
        except (IndexError, ValueError):
            t_quantile = np.nan  # fallback if index doesn't exist
        return t_quantile

    def get_trend(self, time, rate, grb_mask, return_all=False):
        """
        Get the background quadratic trend with outlier rejection in the background
        
        Parameters
        ----------
        time : array (n,)
        rate : array (n,)
        grb_mask : array (n,), dtype `bool`
            True for GRB window. Region excluded from background fit
        return_all : bool
            Changes the returned quantities (see Returns)
        
        Returns:
        -------
        if return_all:
            first_trend  : array (n,)
                The first fit for trend, without background outlier rejection
            ratio  : array (n,)
                Ratio of rate to trend. Used for outlier rejection
        final_trend : array (n,)
            Final trend with background outlier rejection
        bkg_mask : array (n,)
            Mask is True for background outliers
        """
        time = time-time[0]
        p0 = [0, 0, np.median(rate[~grb_mask])]
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            popt, pcov = curve_fit(self.quadratic_trend, time[~grb_mask], rate[~grb_mask], p0)
        first_trend = self.quadratic_trend(time, *popt)
        ratio = rate/first_trend
        rat_clipped = sigma_clip(ratio[~grb_mask], sigma=3, maxiters=100)

        bkg_mask = np.zeros_like(grb_mask)
        bkg_mask[~grb_mask] = rat_clipped.mask
        p0 = [0, 0, np.median(rate[~(bkg_mask|grb_mask)])]

        with warnings.catch_warnings():
            warnings.filterwarnings("error")
            try:
                popt, pcov = curve_fit(self.quadratic_trend, time[~(bkg_mask|grb_mask)], rate[~(bkg_mask|grb_mask)], p0)
                final_trend = self.quadratic_trend(time, *popt)
            except:
                raise OptimizeWarning(" Non-Convergence")

        if return_all:
            return first_trend, ratio, final_trend, bkg_mask
        else:
            return final_trend, bkg_mask

    def get_stats(self, time, rate, grb_mask, for_plot=False):
        """
        Get relevant statistics for the GRB.
        
        Parameters
        ----------
        time : array (n,)
        rate : array (n,)
        grb_mask : array (n,), dtype `bool`
            True for GRB window. Region excluded from background fit
        for_plot : bool
            Changes the returned quantities (see Returns)
        
        Returns
        -------
        if for_plot:
            cumsum : array (n,)
                Outlier Rejected Cumulative Light Curve (normalized)
            bkg_mask : array (n,) dtype bool
                True where bin is outlier. time[~bkg_mask] should be used for plotting vs cumsum
            t05 : float
                Time where cumsum reaches 0.05 (5%)
            t95 : float
                Time where cumsum reaches 0.95 (95%)
        else:
            bkg_rate : float
                Background Rate (counts/s)
            peak_rate : float
                Peak Rate (counts/s)
            tot_counts : float
                Total GRB Counts (counts)
            t90 : float
                T90 of GRB (s)
            cumsum : array (n,)
                Outlier Rejected Cumulative Light Curve
            bkg_mask : array (n,)
                Mask is True for background outliers
            t05 : float
                Time where cumsum reaches 0.05 (5%)
            t95 : float
                Time where cumsum reaches 0.95 (95%)
        Discussion
        ----------
        Varun Bhalerao:
            T05 = first time within the GRB window that you cross the 5% level
            T95 = last time within the GRB window that you cross the 95% line
        Gaurav Waratkar:
            Shouldn't this be the 'first time within the GRB window that you cross 95% line'?
            Since our GRB window selection can be subjective and if there is a grb window that contains a noise at the end, there can be places within this window where the 95% line is crossed multiple times. To be conservative, we were picking a window that is slightly bigger than the obvious GRB.
        Varun Bhalerao: 
            My rationale was that one will pick the GRB window to be "definitely the GRB". But your view seems more valid - we usually select a more conservative window such that I am 100% sure nothing outside this is the GRB.
            So LAST 5% crossing and FIRST 95% crossing are the defining points to be used.
        """
        try:
                final_trend, bkg_mask = self.get_trend(time, rate, grb_mask)
        except OptimizeWarning:
            return [np.nan]*4
        detrend = rate-final_trend

        bkg_rate = np.mean(final_trend[~(grb_mask|bkg_mask)])
        peak_rate = np.max(detrend[grb_mask])
        tot_counts = np.sum(detrend[grb_mask])*np.median(time[1:] - time[:-1])
        tpeak = time[grb_mask][np.argmax(detrend[grb_mask])]
        
        # cumsum = np.cumsum(detrend[~bkg_mask])
        # grb_start_ind = np.where(grb_mask[~bkg_mask])[0][0]
        # grb_stop_ind = np.where(grb_mask[~bkg_mask])[0][-1]
        # -------------------------------------------------
        # ORIGINAL CIFT CODE
        # -------------------------------------------------

        # cumsum = np.cumsum(detrend[~bkg_mask])
        # grb_start_ind = np.where(grb_mask[~bkg_mask])[0][0]
        # grb_stop_ind = np.where(grb_mask[~bkg_mask])[0][-1]

        # -------------------------------------------------
        # ADDED BY HITESH
        # POLIX SAFE VERSION
        # -------------------------------------------------

        cumsum = np.cumsum(detrend[~bkg_mask])

        valid_grb = np.where(
            grb_mask[~bkg_mask]
        )[0]

        # -------------------------------------------------
        # IF ALL GRB BINS WERE REMOVED
        # DURING SIGMA CLIPPING
        # -------------------------------------------------

        if len(valid_grb) == 0:

            if for_plot:

                return (
                    np.full_like(cumsum, np.nan),
                    bkg_mask,
                    np.nan,
                    np.nan
                )

            return (

                np.nan,   # bkg_rate
                np.nan,   # peak_rate
                np.nan,   # tot_counts
                np.nan,   # t90
                np.nan,   # tpeak
                cumsum,
                bkg_mask,
                np.nan,   # t05
                np.nan    # t95
            )

        grb_start_ind = valid_grb[0]

        grb_stop_ind = valid_grb[-1]
              
        _, pre_level, _ = sigma_clipped_stats(cumsum[:grb_start_ind])
        normalized_cumsum = cumsum - pre_level
        _, post_level, _ = sigma_clipped_stats(normalized_cumsum[grb_stop_ind+1:])
        normalized_cumsum = normalized_cumsum/post_level

        try:
            t05 = self.interp_cumsum(time[grb_mask], normalized_cumsum[grb_mask[~bkg_mask]], 0.05, multi=-1)    
            t95 = self.interp_cumsum(time[grb_mask], normalized_cumsum[grb_mask[~bkg_mask]], 0.95, multi=0)
            t90 = t95-t05
        except IndexError:
            t05 = np.nan
            t95 = np.nan
            t90 = np.nan

        if for_plot:
            return normalized_cumsum, bkg_mask, t05, t95
        else:
            return bkg_rate, peak_rate, tot_counts, t90, tpeak, cumsum, bkg_mask, t05, t95

    def sample(self, time, rate, grb_mask, n_runs=5000, seed=27071999):
        """
        Find GRB parameters for `n_runs` generated light-curve.
        
        Parameters
        ----------
        time : array (n,)
        rate : array (n,)
        grb_mask : array (n,), dtype `bool`
            True for GRB window. Region excluded from background fit
        n_runs : int, default : 5000
            Number of runs to use for generating distributions
        seed : int, default : 27071999
            Random seed (for replicability)
        Returns
        -------
        poisson_rate : array (n, n_runs)
            Poisson Generated Light Curves
        bkg_rate_samp : array (n_runs,)
            Sampled Background Rate (counts/s)
        peak_rate_samp : array (n_runs,)
            Sampled Peak Rate (counts/s)
        tot_counts_samp : array (n_runs,)
            Sampled Total GRB Counts (counts)
        t90_samp : array (n_runs,)
            Sampled T90 of GRB (s)
        cumsum : list (length n_runs)
            List of Sampled Outlier Rejected Cumulative Light Curve (ragged list)
        bkg_mask : array (n_runs, n)
            Array of Background Outlier Masks for each sampling. Mask is true for outlier
        t05_samp : array (n_runs,)
            Sampled T05 of GRB (s)
        t95_samp : array (n_runs,)
            Sampled T95 of GRB (s)
        """
        np.random.seed(seed)
        tbin = np.median(time[1:] - time[:-1])
        poisson_rate = np.random.poisson(lam=tbin*rate.reshape(-1,1), size=(rate.size, n_runs))/tbin
        
        bkg_rate_samp = []
        peak_rate_samp = []
        tot_counts_samp = []
        t90_samp = []
        cumsum_samp = []
        bkg_mask_samp = []
        t05_samp = []
        t95_samp = []
        for i in range(n_runs):
            this_bkg_rate, this_peak_rate, this_tot_counts, this_t90, this_tpeak, this_cumsum, this_bkg_mask, this_t05, this_t95 = self.get_stats(time, poisson_rate[:,i], grb_mask)
            bkg_rate_samp = np.append(bkg_rate_samp, this_bkg_rate)
            peak_rate_samp = np.append(peak_rate_samp, this_peak_rate)
            tot_counts_samp = np.append(tot_counts_samp, this_tot_counts)
            t90_samp = np.append(t90_samp, this_t90)
            cumsum_samp.append(this_cumsum)
            bkg_mask_samp.append(this_bkg_mask)
            t05_samp = np.append(t05_samp, this_t05)
            t95_samp = np.append(t95_samp, this_t95)

        # bkg_rate_samp, peak_rate_samp, tot_counts_samp, t90_samp, tpeak_samp, cumsum_samp, bkg_mask_samp, t05_samp, t95_samp = (
        #     np.apply_along_axis(self.get_stats, 0, poisson_rate, time, grb_mask, True)
        # ) 
            
        return poisson_rate, bkg_rate_samp, peak_rate_samp, tot_counts_samp, t90_samp, cumsum_samp, np.array(bkg_mask_samp), t05_samp, t95_samp

    def plot_lc(self, time, rate, grb_mask):
        "Plot the Light Curve with GRB Window and Outlier Points marked"
        first_trend, ratio, final_trend, bkg_mask = self.get_trend(time, rate, grb_mask, return_all=True)
        
        plt.figure(figsize=(10,6))
        plt.plot(time, rate, color='tab:blue', lw=2.5)
        plt.axvspan(*time[grb_mask][[0,-1]].T, 0, 1, alpha=0.2, color='tab:green')
        plt.plot(time, first_trend, color='tab:orange',label="First Trend")
        plt.plot(time, final_trend, color='tab:purple',label="Final Trend")
        plt.scatter(time[bkg_mask], rate[bkg_mask], color='tab:red', label="Outliers")
        plt.scatter(time[grb_mask], rate[grb_mask], color='tab:green', label="GRB")
        plt.xlabel("AstroSat Time (s)", fontsize=labelsize)
        plt.ylabel("Rate (s$^{-1}$)", fontsize=labelsize)
        plt.title("Light Curve with GRB Window", fontsize=titlesize)
        plt.xlim(time[0], time[-1])
        plt.grid(axis='y', zorder=-10)
        plt.legend(fontsize=ticksize)

    def plot_lc_detrend(self, time, rate, grb_mask):
        first_trend, ratio, final_trend, bkg_mask = self.get_trend(time, rate, grb_mask, return_all=True)
        detrend = rate-final_trend
        plt.figure(figsize=(10,6))
        plt.plot(time, detrend, color='tab:blue', lw=2.5)
        plt.axvspan(*time[grb_mask][[0,-1]].T, 0, 1, alpha=0.2, color='tab:green')
        # plt.plot(time, first_trend, color='tab:orange',label="First Trend")
        # plt.plot(time, final_trend, color='tab:purple',label="Final Trend")
        plt.scatter(time[bkg_mask], detrend[bkg_mask], color='tab:red', label="Outliers")
        plt.scatter(time[grb_mask], detrend[grb_mask], color='tab:green', label="GRB")
        plt.xlabel("AstroSat Time (s)", fontsize=labelsize)
        plt.ylabel("Excess Rate (s$^{-1}$)", fontsize=labelsize)
        plt.title("Light Curve with GRB Window", fontsize=titlesize)
        plt.xlim(time[0], time[-1])
        plt.grid(axis='y', zorder=-10)
        plt.legend(fontsize=ticksize)
        

    def plot_lc_cum(self, time, rate, grb_mask):
        "Plot the Cumulative LC with T05 and T95 masked"
        cumsum, bkg_mask, t05, t95 = self.get_stats(time, rate, grb_mask, for_plot=True)
        plt.figure(figsize=(10,6))
        plt.plot(time[~bkg_mask], cumsum, color='tab:blue', lw=2.5, zorder=0)

        [plt.vlines(txx, 0, 1, color='k', linestyles=':', lw=2, zorder=10) for txx in [t05, t95]]

        plt.hlines([0.05, 0.95], time[0], time[-1], color='k', linestyles='--')
        plt.hlines([0.,1], time[0], time[-1], color='k', linestyles='-')
        plt.axvspan(*time[grb_mask][[0,-1]].T, 0, 1, alpha=0.2, color='tab:green', zorder=-1)
        plt.xlim(time[0], time[-1])
        plt.xlabel("AstroSat Time (s)", fontsize=labelsize)
        plt.ylabel("Cumulative Rate (s$^{-1}$)", fontsize=labelsize)
        plt.title(f"Cumulative Light Curve for T90 calculation\nT90: {t95-t05:.2f} s", fontsize=titlesize)

    def plot_lc_sample(self, time, poisson_rate, grb_mask):
        "Plot Poisson Sampled LCs"
        plt.figure(figsize=(10,6))
        plt.plot(time, np.median(poisson_rate, axis=1), color='tab:red', lw=1)
        plt.axvspan(*time[grb_mask][[0,-1]].T, 0, 1, alpha=0.2, color='tab:green')
        plt.fill_between(time, 
                        np.median(poisson_rate, axis=1)-3*np.std(poisson_rate, axis=1), 
                        np.median(poisson_rate, axis=1)+3*np.std(poisson_rate, axis=1), 
                        color='tab:red', alpha=0.5)
        plt.xlabel("AstroSat Time (s)", fontsize=labelsize)
        plt.ylabel("Rate (s$^{-1}$)", fontsize=labelsize)
        plt.xlim(time[0], time[-1])
        plt.suptitle("Poisson Sampled Light Curve", fontsize=titlesize)
        plt.title("Light regions are 3 sigma limits for each bin", fontsize=titlesize-2)
        plt.grid(axis='y', zorder=-10)

    def plot_lc_cum_sample(self, time, cumsum, grb_mask, bkg_mask, t05_samp, t95_samp):
        "Plot Poisson Sampled Cumulative LCs"
        bin_cumsum = []
        for i in range(len(cumsum)):
            this_cumsum = np.zeros(time.size)
            this_cumsum[bkg_mask[i]] = np.nan
            this_cumsum[~bkg_mask[i]] = cumsum[i]
            bin_cumsum.append(this_cumsum)
        bin_cumsum = np.array(bin_cumsum)

        median = np.nanmedian(bin_cumsum, axis=0)
        std = np.nanstd(bin_cumsum, axis=0)

        plt.figure(figsize=(10,6))
        plt.plot(time, median, color='tab:red', lw=2)
        plt.axvspan(*time[grb_mask][[0,-1]].T, 0, 1, alpha=0.2, color='tab:green')
        plt.fill_between(time, 
                        median-3*std, 
                        median+3*std, 
                        color='tab:red', alpha=0.5)

        plt.hlines([0.05*median[-1], 0.95*median[-1]], time[0], time[-1], color='k', linestyles='--')
        plt.hlines([0.,median[-1]], time[0], time[-1], color='k', linestyles='-')

        plt.axvline(np.nanmedian(t05_samp), 0, 1, color='k', ls='--')
        plt.axvline(np.nanmedian(t05_samp) - 3* np.nanstd(t05_samp), 0, 1, color='k', ls=':', lw=1)
        plt.axvline(np.nanmedian(t05_samp) + 3* np.nanstd(t05_samp), 0, 1, color='k', ls=':', lw=1)

        plt.axvline(np.nanmedian(t95_samp), 0, 1, color='k', ls='--')
        plt.axvline(np.nanmedian(t95_samp) - 3* np.nanstd(t95_samp), 0, 1, color='k', ls=':', lw=1)
        plt.axvline(np.nanmedian(t95_samp) + 3* np.nanstd(t95_samp), 0, 1, color='k', ls=':', lw=1)

        plt.xlim(time[0], time[-1])
        plt.xlabel("AstroSat Time (s)", fontsize=labelsize)
        plt.ylabel("Cumulative Rate (s$^{-1}$)", fontsize=labelsize)
        plt.suptitle("Poisson Sampled Cumulative Light Curve", fontsize=titlesize)
        plt.title("Light regions are 3 sigma limits for each bin", fontsize=titlesize-2)
        plt.grid(axis='y', zorder=-10)

    def plot_param_dist(self, bkg_rate_samp, peak_rate_samp, tot_counts_samp, t90_samp):
        "Plot the distributions of the parameters"
        plt.figure(figsize=(10,6))
        plt.subplot(221)
        plt.grid(axis='y', zorder=-1)
        plt.hist(bkg_rate_samp, bins=50, color='tab:red', alpha=0.75, zorder=2, label="Background Rate")
        plt.legend()

        plt.subplot(222)
        plt.grid(axis='y', zorder=-1)
        plt.hist(peak_rate_samp, bins=50, color='tab:red', alpha=0.75, zorder=2, label="Peak Rate")
        plt.legend()

        plt.subplot(223)
        plt.grid(axis='y', zorder=-1)
        plt.hist(tot_counts_samp, bins=50, color='tab:red', alpha=0.75, zorder=2, label="Total GRB Counts")
        plt.legend()

        plt.subplot(224)
        plt.grid(axis='y', zorder=-1)
        plt.hist(t90_samp[~np.isnan(t90_samp)], bins=50, color='tab:red', alpha=0.75, zorder=2, label="T90")
        plt.legend()
        plt.suptitle("Parameter Distributions", fontsize=titlesize)

    def asymmetric_errors(self, original_value, array):
        "Statistics for each parameter. Histogram is generated twice. Can fix?"
        counts, bins = np.histogram(array[~np.isnan(array)], bins=50)
        bins = 0.5*(bins[1:] + bins[:-1])
        
        cumsum = np.cumsum(counts)/np.sum(counts)
        c05 = self.interp_cumsum(bins, cumsum, 0.05, multi=-1)
        c95 = self.interp_cumsum(bins, cumsum, 0.95, multi=0)
        return original_value-c05, c95-original_value

    def onclick(self, event):
        
        time_ = event.xdata
        global start_stop
        start_stop.append(time_)
        
        # Disconnect after 2 clicks
        if len(start_stop) == 2:
            fig.canvas.mpl_disconnect(cid)
            plt.close()
            
        return
    
    def t90_stats(self, lc, pre, post, outfile, tmin, tmax, triggertime, tstart, tstop, n_runs, exclude_quads, no_recenter):

        if triggertime is not None:
            tmin = triggertime - pre
            tmax = triggertime + post
        elif tmin is not None and tmax is not None:
            tmin = tmin
            tmax = tmax
        else:
            raise NotImplementedError("Default times for tmin and tmax are not implemented. Please provide either --triggertime, pre, post or --tmin AND --tmax")
        
        if outfile is None:
            if triggertime is not None:
                outfile = f'{triggertime}'    
            else:
                outfile = f'{(tmin+tmax)/2}'

        quads = [0, 1, 2, 3]

        if exclude_quads is not None:
            if isinstance(exclude_quads, str):
                exclude_quads = exclude_quads.replace('[','').replace(']','').split(',')
            
            for quad in exclude_quads:
                if quad in quads:
                    quads.remove(quad)

        time, rate = self.get_total_data(lc, quads, tmin, tmax)

        if tstart is not None and tstop is not None:
            tstart = tstart
            tstop = tstop
        else:
            # raise NotImplementedError("Automated GRB window selection is not implemented. Please provide BOTH --tstart and --tstop")

            # fig = plt.figure()
            # ax = fig.add_subplot(111)
            # plt.step(time, rate)
            # plt.xlabel('Time (AstroSat seconds)')
            # plt.ylabel('Count rate')
            # plt.axvline([triggertime], color='k', linestyle='dashed', label='Marked times',alpha=0.7)
            # ax.set_xlim(tmin, tmax) 
            # start_stop=[]

            # #Call onclick function
            # cid = fig.canvas.mpl_connect('button_press_event', onclick)
            
            # plt.show()
            
            # tstart = start_stop[0]
            # tstop = start_stop[1]
            
            tstart, tstop = self.select_interval_with_plotly(time, rate, triggertime)


        grb_mask = (time<tstop)&(time>tstart) 
        original_bkg_rate, original_peak_rate, original_tot_counts, original_t90, original_tpeak, original_cumsum, original_bkg_mask, original_t05, original_t95 = self.get_stats(time, rate, grb_mask)
        poisson_rate, bkg_rate_samp, peak_rate_samp, tot_counts_samp, t90_samp, cumsum, bkg_mask, t05_samp, t95_samp = self.sample(time, rate, grb_mask, n_runs=n_runs)

        params = ['bkg_rate', 'peak_rate', 'tot_counts', 't90']
        param_name = ["Background Rate", "Peak Rate above Background", "Total Counts", "T90"]
        param_unit = ["counts/s", "counts/s", "counts", "s"]
        mean_fmts = ['.1f', '.1f', '.0f', '.2f']
        err_fmts = ['.1f', '.1f', '.0f', '.2f']

        out_txt = f"Quadrants Used: {quads}\n"
        out_txt += f"Time Interval Used : {time[0]}\t{time[-1]}\n"
        out_txt += f"Number of Runs: {n_runs}\n"
        out_txt += f"Fraction of T90 measurements rejected = {np.sum(np.isnan(t90_samp))/t90_samp.size*100:.1f}% \n"
        out_txt += f"Time Binning: {np.median(time[1:]-time[:-1]):2.1e} s\nTime of Peak Rate: {original_tpeak}\n"
        out_txt += f"t05: {original_t05}\n"
        out_txt += f"t95: {original_t95}\n"
        
        for i, param in enumerate(params):
            original = eval(f'original_{param}')
            lower, upper = self.asymmetric_errors(eval(f"original_{param}"), eval(f"{param}_samp"))
            out_txt += f"{param_name[i]}:  {original:{mean_fmts[i]}} (+{upper:{err_fmts[i]}} -{lower:{err_fmts[i]}}) {param_unit[i]}\n"
        
        # Save the output text
        text = str(round(original_t90, 2))
        with open(f'{outfile}_{text}.txt', 'w') as f:
            f.write(out_txt)
        
        rejection_frac = round(np.sum(np.isnan(t90_samp)) / t90_samp.size * 100, 1)
        
        # Return the stats and the out_txt content
        stats = {
            "bkg_rate": original_bkg_rate,
            "peak_rate": original_peak_rate,
            "tot_counts": original_tot_counts,
            "pre_interval": pre,
            "post_interval": post,
            "t90": round(original_t90, 2),
            "t05": round(original_t05, 2),
            "t95": round(original_t95, 2),
            "tpeak": original_tpeak,
            "cumsum": original_cumsum,
            "bkg_mask": original_bkg_mask,
            "Fraction of T90 measurements rejected": rejection_frac,
            "Quadrants Used": str(quads),
        }


        plotfile = PdfPages(f'{outfile}_{text}.pdf')

        self.plot_lc(time, rate, grb_mask)
        plotfile.savefig()
        plt.clf()

        self.plot_lc_detrend(time, rate, grb_mask)
        plotfile.savefig()
        plt.clf()

        self.plot_lc_cum(time, rate, grb_mask)
        plotfile.savefig()
        plt.clf()

        self.plot_lc_sample(time, poisson_rate, grb_mask)
        plotfile.savefig()
        plt.clf()

        self.plot_lc_cum_sample(time, cumsum, grb_mask, bkg_mask, t05_samp, t95_samp)
        plotfile.savefig()
        plt.clf()

        self.plot_param_dist(bkg_rate_samp, peak_rate_samp, tot_counts_samp, t90_samp)
        plotfile.savefig()
        plt.clf()

        plotfile.close()
        
        return stats, out_txt

    def call_t90_stats(self, triggertime, tbin, czt_eband, veto_eband, pre_interval, post_interval, gstart, gstop, is_veto, n_runs, dir, output_dir, filename_string, exclude):
        """
        Calls t90_stats directly with correct arguments extracted from the original subprocess command.
        """
            
        def lc(tbin):
            if is_veto:
                return f'{dir}/lcs/{filename_string}_veto_{tbin}_{veto_eband}'
                
            else:
                return f'{dir}/lcs/{filename_string}_{tbin}_{czt_eband}'
            
        def outfile(tbin):
            # Ensure the output directory exists
            seventid = f"S{triggertime}"
            os.makedirs(f'{output_dir}/t90results/{seventid}', exist_ok=True)
            
            if is_veto:
                return f'{output_dir}/t90results/{seventid}/t90_{filename_string}_{tbin}_veto'
            else:
                return f'{output_dir}/t90results/{seventid}/t90_{filename_string}_{tbin}_czt'

        # Call t90_stats directly
        stats, out_txt = self.t90_stats(
            lc= lc(tbin),  # or use any correct lightcurve data source
            pre=pre_interval,
            post=post_interval,
            outfile=outfile(tbin),
            tmin=gstart,
            tmax=gstop,
            triggertime=triggertime,
            tstart=gstart,  # Assuming you have start time info
            tstop=gstop,  # Assuming you have stop time info
            n_runs=n_runs,
            exclude_quads=exclude,
            no_recenter=False  # Set as required (True/False)
        )

        return stats, out_txt
        