from typing import TYPE_CHECKING
if TYPE_CHECKING:
    from Orbit import Orbit
    from logging import Logger
from .Detector import Detector
from Lightcurve import Lightcurve
import numpy.typing as npt
import numpy as np
from astropy.io import fits
from astropy.table import Table
import os

EPS = 0.1

class Veto(Detector):

    def __init__(self, config: dict, logger: "Logger") -> None:
        self.config = config
        self.id = 'V'
        self.time_bins: list[float] = config['veto_time_bins']
        self.energy_bands: dict[int, list[float]] = config['veto_energy_bands']
        self.quadrants: list[int] = [0, 1, 2, 3, 4]
        self.quadnames: list[str] = ['A', 'B', 'C', 'D', 'S']
        self.cutoff: int = config['veto_cutoff']
        self.emin: int = self.config["veto_emin"]
        self.emax: int = self.config["veto_emax"]
        self.ebin: int = self.config["veto_ebin"]
        self.gains: np.ndarray = np.array(self.config['veto_gains'])
        self.offsets: np.ndarray = np.array(self.config['veto_offsets'])
        self.logger = logger
    
    def get_binned_lc(self, orbit: "Orbit") -> list[dict[tuple[float, int], Lightcurve]]:
        """
        Get the binned lightcurves for each time bin and energy band, for each SAA split
        
        Args:
            orbit (Orbit): object
        
        Returns:
            lc (list[dict[tuple[float, int], Lightcurve]]) : list of dictionaries for each SAA split, 
            each dictionary contains the lightcurve objects for each time bin and energy band
        """
 
        lc: list[dict[tuple[float, int], Lightcurve]] = [{
            (tbin, ebin): Lightcurve(orbit.orbit, split, tbin, ebin, self, self.config, self.logger)
            for ebin in self.energy_bands.keys()
            for tbin in self.time_bins
        } for split in range(orbit.num_splits)]

        qc_hdu = fits.open(orbit.quad_clean, mode="readonly", memmap=False)
        tbl = Table(qc_hdu[5].data)                                     #type: ignore
        qc_hdu.close()

        for ebin in self.energy_bands.keys():
            erange = self.energy_bands[ebin]

            quad_cmin = ((erange[0] - self.offsets) / self.gains).astype(int)
            quad_cmax = ((erange[1] - self.offsets) / self.gains).astype(int)

            veto_lc_arrs: list[npt.NDArray] = [ np.sum(
                tbl[tbl['QuadID'] == quad]['VetoSpec'][:, quad_cmin[quad]:quad_cmax[quad]+1], axis=1    #type: ignore
            ) for quad in range(4)]

            veto_time_arrs: list[npt.NDArray] = [np.array(tbl[tbl['QuadID'] == quad]['Time']) for quad in range(4)]       #type: ignore
            
            self.logger.debug(f"Veto data read for energy band {erange}")
            
            min_time = max([veto_time_arrs[quad][0] for quad in range(4)])
            max_time = min([veto_time_arrs[quad][-1] for quad in range(4)])

            for tbin in self.time_bins:
                
                time_arr = np.arange(min_time + (tbin - 1) / 2, max_time + tbin, tbin)
                rate_arrs = [np.zeros_like(time_arr) for _ in range(4)]
                
                for quad in range(4):
                    
                    bin_ind = 0
                    arr_ind = 0
                    
                    while bin_ind < len(time_arr) and arr_ind < len(veto_time_arrs[quad]):
                        
                        if abs(time_arr[bin_ind] - veto_time_arrs[quad][arr_ind]) < (tbin - 1) / 2 + EPS:
                            rate_arrs[quad][bin_ind] += veto_lc_arrs[quad][arr_ind] / tbin
                            arr_ind += 1
                            
                        elif time_arr[bin_ind] - veto_time_arrs[quad][arr_ind] >= (tbin - 1) / 2 + EPS:
                            arr_ind += 1
                        
                        else:
                            bin_ind += 1
                
                for quad in self.quadrants:
                    if quad == 4: continue
                    
                    if os.path.exists(f"{orbit.result_dir}/lcs/{orbit.orbit}_veto_{tbin}_{ebin}_Q{quad}.fits"): 
                        self.logger.debug(f"Lightcurve already exists: {orbit.result_dir}/lcs/{orbit.orbit}_veto_{tbin}_{ebin}_Q{quad}.fits")
                        continue

                    self.logger.debug(f"Writing binned veto lightcurve to {orbit.result_dir}/lcs/{orbit.orbit}_veto_{tbin}_{ebin}_Q{quad}.fits")
                    c1 = fits.Column(name='time',array=time_arr,format='D')
                    c2 = fits.Column(name='orig_vetocts',array=rate_arrs[quad],format='D')
                    newtbl = fits.BinTableHDU.from_columns([c1,c2])
                    newtbl.writeto(f"{orbit.result_dir}/lcs/{orbit.orbit}_veto_{tbin}_{ebin}_Q{quad}.fits", overwrite=True)
                
                lcs = orbit.split_on_SAA(time_arr, rate_arrs)
                for split in range(orbit.num_splits):
                    lc[split][tbin, ebin].set_lc(*lcs[split])
                
                self.logger.debug(f"Veto LC splitting done for tbin: {tbin}")

        return lc
    
    def get_binned_hist(self, orbit: "Orbit", triggers: list[tuple[float, float]]) -> tuple[list, list, list[list]]:
        """
        Generates the histograms near the triggers
        Args:
            orbit (Orbit): The orbit object containing the event data and other information.
            triggers (list[tuple[float, float]]): A list of tuples containing the trigger time and last trigger time for each time bin.
        
        Returns:
            tuple (tuple[list, list, list[list]]): 
                A tuple containing the time arrays (x-axis for all time bins) (they are same for all energy bins), 
                energy bins (y-axis for differnt quadrants) (they are same for all time bins), 
                and histograms (list of lists) for each time bin and quadrant.
        """

        qc_hdu = fits.open(orbit.quad_clean)
        veto_data_table = Table(qc_hdu[5].data) #type: ignore
        quad_cmin = ((self.emin - self.offsets) / self.gains).astype(int)
        quad_cmax = ((self.emax - self.offsets) / self.gains).astype(int)
        quad_cbin = np.maximum((self.ebin / self.gains).astype(int), 1)
        quad_ebin_arrs = [self.gains[quad]* np.arange(quad_cmin[quad], quad_cmax[quad] + quad_cbin[quad], quad_cbin[quad]) + self.offsets[quad] for quad in range(4)]

        quad_ebinned_hists = []
        quad_time = []
        for quad in range(4):
            data = veto_data_table[veto_data_table["QuadID"] == quad]
            quad_time.append(data["Time"]) #type: ignore
            unbinned: np.ndarray = data["VetoSpec"] #type: ignore
            quad_ebinned_hists.append(np.array([np.sum(unbinned[:, c : c + quad_cbin[quad]], axis=1) for c in range(quad_cmin[quad], quad_cmax[quad], quad_cbin[quad])]).T)

        hists = []
        time_arrs = []

        for tbin, (trigger, last_trigger) in zip(self.time_bins, triggers):

            tmin = max(trigger - tbin * 50, max([quad_time[quad][0] for quad in range(4)]))
            tmax = min(last_trigger + tbin * 50, min([quad_time[quad][-1] for quad in range(4)]))

            time_arr = np.arange(tmin, tmax + tbin, tbin)
            quad_hists = []

            for quad in range(4):

                hist = []
                for i in range(len(time_arr) - 1):
                    lind = np.searchsorted(quad_time[quad], time_arr[i])
                    rind = np.searchsorted(quad_time[quad], time_arr[i + 1])
                    hist.append(np.sum(quad_ebinned_hists[quad][lind:rind], axis=0))
                
                quad_hists.append(np.array(hist))
            
            hists.append(quad_hists)
            time_arrs.append(time_arr)
        
        return time_arrs, quad_ebin_arrs, hists
