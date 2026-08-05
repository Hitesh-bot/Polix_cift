import numpy as np
import numpy.typing as npt
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import pandas as pd

from astropy.stats import sigma_clipped_stats
from scipy.signal import savgol_filter
from utils import median_filter

from enum import Enum
from typing import TYPE_CHECKING
if TYPE_CHECKING:
    from Detectors import Detector
    from logging import Logger

LC_STATUS = Enum('LC_STATUS', 'INITIALIZED SET DETRENDED')

class Lightcurve:
    """
    Class to store and process lightcurve data corresponding to a time bin
    and energy band of the quadrants of a detector. Additionaly we add 
    another quadrant 'S' which is the sum of all quadrants.
    
    NOTE: The processing has to follow the following steps: 
        __init__ -> set_lc (-> remove_bad_quads) -> detrend
    
    Attributes:
        tbin (float): time bin in seconds
        ebin (int): energy bin index
        det (Detector): detector object
        erange (list[float]): energy range of the energy bin
        filtertype (str): type of filter to use for detrending. Can only be 'savgol' or 'median'
        filterorder (int): order of the filter in case of savgol filter
        filterwidth (int): width of the filter
        filterbins (int): number of bins to consider for the filter, generally needs to be odd
        time (npt.NDArray[np.float64]): time array for the lightcurve
        rates (npt.NDArray[np.float64]): rate arrays for the lightcurve including the S quadrant
        num_quads (int): number of quadrants
        quadnames (list[str]): names of the quadrants
        length (int): length of the lightcurve data
        starttime (float): start time of the lightcurve data
        endtime (float): end time of the lightcurve data
        trend (npt.NDArray[np.float64]): trend of the lightcurve data
        detrended (npt.NDArray[np.float64]): detrended lightcurve data
        threshold (npt.NDArray[np.float64]): threshold for bad bins
        mask (npt.NDArray[bool_]): mask for bad bins
        stats (npt.NDArray[np.float64]): statistics of the lightcurve data storing quadrantwise mean and median
    
    Methods:
        set_lc: Set the lightcurve data for the all quadrants
        remove_bad_quads: Remove the bad quadrants from the lightcurve data and return a new Lightcurve object
        detrend: Detrend the lightcurve data using either a savgol filter or a median filter
        get_stats: Calculate the statistics of the lightcurve data around a detection
        plot: Plots the lightcurve, trend and detrended data for all quadrants
    """

    def __init__(self, orbit: int, split: int, tbin: float, ebin: int, det: "Detector", config: dict, logger: "Logger") -> None:
        """
        Initialize the Lightcurve object with the time bin, energy bin, detector
        
        Args:
            orbit (int): Orbit number
            split (int): Split number
            tbin (float): Time bin in seconds
            ebin (int): Energy bin index
            det (Detector): Detector object
            config (dict): Parsed config file
            logger (Logger): Logger
        """

        self.orbit = orbit
        self.split = split
        self.tbin = tbin
        self.ebin = ebin
        self.det = det
        self.erange = det.energy_bands[ebin]
        self.filtertype: str = config['filtertype']
        assert self.filtertype == 'savgol' or self.filtertype == 'median'

        self.filterorder: int = config['filterorder']
        self.filterwidth: int = config['filterwidth']
        self.bad_quad_frac_cutoff: float = config['bad_quad_frac_cutoff']
        self.bad_quad_dip_cutoff: int = config['bad_quad_dip_cutoff']
        self.logger = logger
        
        self.status = LC_STATUS.INITIALIZED
    
    def __repr__(self) -> str:
        """
        Returns:
            str: String representation of the Lightcurve object
        """
        return f"Orbit: {self.orbit}, Split: {self.split}, tbin: {self.tbin}, Energy bin: {self.erange}, Detector: {self.det.id}"

    def set_lc(self, time: npt.NDArray[np.float64], rates: npt.NDArray, mask: npt.NDArray[np.bool_] | None = None) -> None:
        """
        Set the lightcurve data for the all quadrants
        NOTE: This takes the data of the 4 quadrants and calculates the 'S' quadrant
        
        Args:
            time (npt.NDArray[np.float64]): Time arrays for the lightcurve excluding the S quadrant
            rates (npt.NDArray[np.float64]): Rate arrays for the lightcurve excluding the S quadrant
            mask (npt.NDArray[np.bool_], optional): Mask for bad bins
        """

        assert time.shape[0] == rates.shape[1], "Different shapes of time and rates"
        assert rates.shape[0] == 4, "4 Quadrants not given to set lc"

        self.time = time
        self.rates = np.vstack([rates, np.sum(rates, axis=0)])
        
        # Mask for S quadrant is the logical OR of the masks of the 4 quadrants
        if mask is None: mask = np.zeros_like(rates, dtype=bool)
        self.mask = np.vstack([mask, np.any(mask, axis=0)])
        self.num_quads = 5
        self.quadnames = ['A', 'B', 'C', 'D', 'S']
        self.length = time.shape[0]
        self.starttime = time[0]
        self.endtime = time[-1]

        # The numer of filter bins is generally an odd integer
        self.filterbins: int = min(int(self.filterwidth / self.tbin), self.length)
        if self.filterbins % 2 == 0: self.filterbins += 1
        
        self.logger.debug(f"Lightcurve set for {self}")
        self.status = LC_STATUS.SET
    
    def remove_bad_quads(self, bad_quads: list[int]) -> "Lightcurve":
        """ 
        Create a new Lightcurve object with the bad quadrants removed and return a new Lightcurve object.
        Quadrant 4 ('S') is not allowed to be removed.
        """
        assert self.status != LC_STATUS.INITIALIZED, "Lightcurve not set"
        assert 4 not in bad_quads
        
        # The procedure here is to copy the lightcurve object,
        # Remove the bad quadrants, 
        # Recalculate the S quadrant (and its mask, threshold, trend)

        new_lc = Lightcurve(self.orbit, self.split, self.tbin, self.ebin, self.det, {
            'filtertype': self.filtertype,
            'filterorder': self.filterorder,
            'filterwidth': self.filterwidth,
            'bad_quad_frac_cutoff': self.bad_quad_frac_cutoff,
            'bad_quad_dip_cutoff': self.bad_quad_dip_cutoff
        }, self.logger)

        # Copy attributes
        new_lc.time         = self.time
        new_lc.length       = self.length
        new_lc.starttime    = self.starttime
        new_lc.endtime      = self.endtime
        new_lc.filterbins   = self.filterbins

        # Remove bad quadrants
        new_lc.num_quads    = self.num_quads - len(bad_quads)
        new_lc.quadnames    = [name for i, name in enumerate(self.quadnames) if i not in bad_quads]
        new_lc.rates        = np.delete(self.rates, bad_quads, axis=0)
        new_lc.mask         = np.delete(self.mask, bad_quads, axis=0)

        # Recalculate the 'S' quadrant, which is always the last quadrant, hence indexed -1
        new_lc.rates[-1]    = np.sum(new_lc.rates[:-1], axis=0)
        new_lc.mask[-1]     = np.any(new_lc.mask[:-1], axis=0)
        
        new_lc.status = LC_STATUS.SET

        if self.status == LC_STATUS.DETRENDED:
            
            # Recalculate the trend, detrended and threshold arrays for S quadrant of the new Lightcurve
            # See self.detrend() for details
            new_lc.trend     = np.delete(self.trend, bad_quads, axis=0)
            new_lc.detrended = np.delete(self.detrended, bad_quads, axis=0)
            new_lc.threshold = np.delete(self.threshold, bad_quads, axis=0)
            
            if self.filtertype == 'savgol':
                new_lc.trend[-1] = savgol_filter(
                    pd.Series(np.ma.MaskedArray(new_lc.rates[-1], mask=new_lc.mask[-1])).interpolate().to_numpy(), 
                    self.filterbins, 
                    self.filterorder
                )
            elif self.filtertype == 'median':
                new_lc.trend[-1] = median_filter(new_lc.rates[-1], new_lc.mask[-1], self.filterbins)
            
            else:
                raise NotImplementedError("Filter type not implemented")
            
            new_lc.detrended[-1] = new_lc.rates[-1] - new_lc.trend[-1]
            new_lc.threshold[-1] = 3*np.sqrt(np.mean(new_lc.rates[-1]))
            new_lc.mask[-1] = new_lc.mask[-1] | np.isnan(new_lc.detrended[-1]) | ((new_lc.detrended[-1] + new_lc.threshold[-1]) < 0)
            
            new_lc.status = LC_STATUS.DETRENDED

        self.logger.debug(f"Created new Lightcurve with bad quadrants {bad_quads} removed: {new_lc}")
        return new_lc

    def detrend(self) -> None:
        """
        Detrend the lightcurve data using either a savgol filter or a median filter
        Threshold for bad bins is set to -3 sigma of the mean rate
        """
        
        if self.status == LC_STATUS.DETRENDED:
            return
        
        if self.filtertype == 'savgol':
            
            # Savgol filter requires the data to be continuous
            # We use pandas.interpolate() to fill the masked values
            self.trend = np.array([
                savgol_filter(
                    pd.Series(np.ma.MaskedArray(rate, mask=mask)).interpolate().to_numpy(), 
                    self.filterbins, 
                    self.filterorder
                ) for rate, mask in zip(self.rates, self.mask)])
            
        elif self.filtertype == 'median':
            
            # See utils.median_filter() for details
            self.trend = np.array([
                median_filter(rate, mask, self.filterbins)
            for rate, mask in zip(self.rates, self.mask)])
            
        else:
            raise NotImplementedError("Filter type not implemented")
        
        self.detrended = self.rates - self.trend
        
        # Added an axis in the threshold array, to make it broadcastable
        self.threshold = np.expand_dims(3*np.sqrt(np.mean(self.rates, axis=1)), axis=1)
        self.mask = self.mask | np.isnan(self.detrended) | ((self.detrended + self.threshold) < 0)
        
        self.status = LC_STATUS.DETRENDED
    
    def get_stats(self, ind: int) -> tuple[float, npt.NDArray[np.float64], list[str]]:
        """
        Calculate the statistics of the lightcurve data around a detection

        Args:
            ind (int): Index of the detection/trigger in the lightcurve data

        Returns:
            tuple[float, npt.NDArray[np.float64], list[str]]:
            Time of the detection, significance of the detection in all quadrants, bad quadrants
        """
        
        assert self.status == LC_STATUS.DETRENDED, "Lightcurve not detrended"
        
        # Window = 10 bins before || 10 bins during || 10 bins after
        lind, rind = max(ind-10, 0), min(ind+20, self.length-1)
        trig_time = self.time[ind]
        
        # "Badness" of a quadrant has been quantified by 2 statistics
        #   -- how much of the event window is masked
        #   -- how many times the mask fluctuates within this window
        # Both of these are heuristical cuts

        bad_quads = []
        for quad, quadname in enumerate(self.quadnames):
            num_bad = np.sum(self.mask[quad, lind:rind+1])
            cnt_dip = 0

            for i in range(lind, rind):
                if self.mask[quad, i] and self.mask[quad, i+1] == False:
                    cnt_dip += 1
                    
            if num_bad > self.bad_quad_frac_cutoff * (rind - lind + 1) or cnt_dip > self.bad_quad_dip_cutoff:
                bad_quads.append(quadname)
        
        # Significance is essentially the SNR,
        # and the signal is assumed to correspond to the max countrate within the interval 

        sig = []
        for quad in range(self.num_quads - 1):
        
            mean, _, sigma = sigma_clipped_stats(
                self.rates[quad, lind:rind+1], 
                mask=self.mask[quad, lind:rind+1], 
                sigma=3, 
                maxiters=2
            )
            if sigma == 0: sigma = 1

            sig.append((np.max(self.detrended[quad, lind:rind+1]) - mean) / sigma)

        return trig_time, np.array(sig), bad_quads
    
    def plot(self, pdf: PdfPages) -> None:
        """
        Plots the lightcurve, trend and detrended data for all quadrants

        Args:
            pdf (PdfPages): The pdf file to save the plots
        """
        
        assert self.status == LC_STATUS.DETRENDED, "Lightcurve not detrended"

        try:        
            for i in range(self.num_quads):

                fig, axs = plt.subplot_mosaic([['Rate', 'Rate'], ['Detrended', 'Distribution']], layout='constrained')
                axs['Rate'].plot(self.time[~self.mask[i]], self.rates[i][~self.mask[i]])
                axs['Rate'].plot(self.time, self.trend[i])
                axs['Rate'].set_xlim(self.starttime, self.endtime)
                axs['Rate'].set_xlabel("Time (s)")
                axs['Rate'].set_ylabel("Rate (counts/s)")
                axs['Rate'].set_title(f"Countrate in time bin {self.tbin}, energy range {self.erange}, quad {self.quadnames[i]}")

                axs['Detrended'].plot(self.time, self.detrended[i])
                axs['Detrended'].axhline(-self.threshold[i], linestyle='--', c='r')
                axs['Detrended'].set_xlim(self.starttime, self.endtime)
                axs['Detrended'].set_title("Detrended")

                axs['Distribution'].hist(self.detrended[i], 50, orientation='horizontal')
                axs['Distribution'].axhline(-self.threshold[i], linestyle='--', c='r')
                axs['Distribution'].set_title("Distribution")

                axs['Distribution'].sharey(axs['Detrended'])
                
                pdf.savefig(fig)
                plt.close(fig)

        except Exception as e:
            self.logger.error(f"Error in plotting lightcurve: {e}")
