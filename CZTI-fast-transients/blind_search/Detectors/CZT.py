from typing import TYPE_CHECKING
if TYPE_CHECKING:
    from Orbit import Orbit
    from logging import Logger
from Lightcurve import Lightcurve
from .Detector import Detector
import glob
import subprocess
from astropy.io import fits
import numpy.typing as npt
import numpy as np
import os

class CZT(Detector):
    """
    Class for CZTI detector, handles the lightcurve generation (with livetime correction)
    and histogram for spectrograms near triggers.
    """

    def __init__(self, config: dict, logger: "Logger") -> None:
        self.config = config
        self.logger = logger
        self.id = 'Z'
        self.time_bins: list[float] = config['czt_time_bins']
        self.energy_bands: dict[int, list[float]] = config['czt_energy_bands']
        self.quadrants: list[int] = [0, 1, 2, 3, 4]
        self.quadnames: list[str] = ['A', 'B', 'C', 'D', 'S']
        self.cutoff: int = config['czt_cutoff']
        self.emin: int = self.config["czt_emin"]
        self.emax: int = self.config["czt_emax"]
        self.ebin: int = self.config["czt_ebin"]
        self.lt_correction: bool = self.config["czt_lt_correction"]
        self.lt_tbin: float = self.config["czt_lt_tbin"]
        self.lt_threshold: float = self.config["czt_lt_threshold"]
    
    def get_binned_lc(self, orbit: "Orbit") -> list[dict[tuple[float, int], Lightcurve]]:
        """
        Get the binned lightcurves for each time bin and energy band, for each SAA split
        
        Args:
            orbit (Orbit): object
        
        Returns:
            lc (list[dict[tuple[float, int], Lightcurve]]) : list of dictionaries for each SAA split, 
            each dictionary contains the lightcurve objects for each time bin and energy band
        """
 
        # The first list is for each split
        # The dictionary has keys as (time_bin, energy_bin) 
        # and values as the lightcurve object, which are only initialized here
        lc: list[dict[tuple[float, int], Lightcurve]] = [{
            (tbin, ebin): Lightcurve(orbit.orbit, split, tbin, ebin, self, self.config, self.logger)
            for ebin in self.energy_bands.keys()
            for tbin in self.time_bins
        } for split in range(orbit.num_splits)]
        
        if self.lt_correction:
            
            # To apply livetime correction, we need the fractional exposure from the livetime file
            # We also mannually bin the lcs for each time bin, which is calculated from the base time bin lc
            # We then correct the rate by dividing it by the fractional exposure
            
            # NOTE: The time bins SHOULD BE a multiple of the livetime bin size, the base time bin may not.
            # But in our case the base time bin equals the livetime bin size
            
            self.logger.debug(f"Applying livetime correction")
            
            # Quadrant wise livetime time and fractional exposure arrays
            lt_quad_time: list[npt.NDArray] = []
            lt_quad_frac: list[npt.NDArray] = [] 
            
            with fits.open(orbit.quad_livetime, mode="readonly", memmap=False) as lt_hdu: #type: ignore
                for quad in range(4):
                    lt_quad_time.append(lt_hdu[quad + 1].data['TIME'])
                    lt_quad_frac.append(lt_hdu[quad + 1].data['FRACEXP'])

            # Different energy bands are binned separately
            base_ebin_quad_time: list[list[npt.NDArray]] = []
            base_ebin_quad_rate: list[list[npt.NDArray]] = []
            for ebin in self.energy_bands.keys():
                lt_lc_path = f"{orbit.result_dir}/lcs/{orbit.orbit}_{self.lt_tbin}_{ebin}"
                weights = f"{lt_lc_path}_weights.evt"
                
                if len(glob.glob(f"{lt_lc_path}*.lc")) == 0:
                    try:
                        subprocess.call(f"cztbindata inevtfile={orbit.quad_clean} mkffile={orbit.mkf} "
                        + f"badpixfile={orbit.quad_badpix} quadsToProcess=- badpixThreshold=0 "
                        + f"livetimefile={orbit.quad_livetime} outputtype=lc emin={self.energy_bands[ebin][0]} "
                        + f"emax={self.energy_bands[ebin][1]} generate_eventfile=yes timebinsize={self.lt_tbin} "
                        + f"outfile={lt_lc_path} outevtfile={weights} maskWeight=no rasrc=0.0 decsrc=0.0 "
                        + f"clobber=yes history=yes debug=no > /dev/null 2>&1", shell=True)
                        self.logger.info("Generated background substracted source spectrum (with response) and light curve by mask-weighting")
                    except Exception as e:
                        self.logger.error(f"Error in generating base time bin lightcurve: {e}")
                else:
                    self.logger.info("Already generated background substracted source spectrum (with response) and light curve by mask-weighting")

                base_quad_time: list[npt.NDArray] = []
                base_quad_rate: list[npt.NDArray] = []
                
                for quad in range(4):
                    with fits.open(f"{lt_lc_path}_Q{quad}.lc", mode="readonly", memmap=False) as lt_hdu: #type: ignore
                        base_quad_time.append(lt_hdu[1].data['TIME'])
                        base_quad_rate.append(lt_hdu[1].data['RATE'])
                
                base_ebin_quad_time.append(base_quad_time)
                base_ebin_quad_rate.append(base_quad_rate)

            self.logger.debug(f"Generated lt time bin lightcurves using bindata")
            for tbin in self.time_bins:
                
                bin_ratio = int(round(tbin / self.lt_tbin))

                # Arrays for all the quadrants and energy bands
                time_arrs: list[npt.NDArray] = []
                rate_arrs: list[npt.NDArray] = []
                mask_arrs: list[npt.NDArray] = []
                
                for ebin in self.energy_bands.keys():
                    
                    for quad in self.quadrants:
                        if quad == 4: continue
                        time = base_ebin_quad_time[ebin][quad]
                        rate = base_ebin_quad_rate[ebin][quad]
                        
                        # LT correction starts here
                        
                        # we use numpy reshaping to bin the lc
                        rem = len(time) % bin_ratio     # The last 'rem' bins of the base are removed
                        rate = np.mean(np.reshape(rate[:len(time) - rem], (-1, bin_ratio)), axis=1)
                        time = np.mean(np.reshape(time[:len(time) - rem], (-1, bin_ratio)), axis=1)
                        mask = np.zeros_like(rate, dtype=bool)
                        
                        # ind is the index of the first bin of the livetime lc that corresponds to the first bin of the binned lc
                        ind = int((time[0] - lt_quad_time[quad][0] - self.lt_tbin / 2) / self.lt_tbin) + 1
                        
                        for i in range(len(time)):
                        
                            frac = 0
                            for j in range(ind + i * bin_ratio, ind + (i + 1) * bin_ratio):
                                if j < len(lt_quad_frac[quad]): frac += lt_quad_frac[quad][j]
                            frac /= tbin
                        
                            if frac < self.lt_threshold: mask[i] = True
                            else: rate[i] /= frac
                        
                        time_arrs.append(time)
                        rate_arrs.append(rate)
                        mask_arrs.append(mask)
                        
                        lc_path = f"{orbit.result_dir}/lcs/{orbit.orbit}_{tbin}_{ebin}_Q{quad}.lc"
                        
                        if os.path.exists(lc_path): 
                            self.logger.debug(f"Lightcurve already exists: {lc_path}")
                            continue

                        self.logger.debug(f"Writing lt corrected lightcurve to {lc_path}")
                        c1 = fits.Column(name='TIME',array=time,format='D')
                        c2 = fits.Column(name='RATE',array=rate,format='D')
                        newtbl = fits.BinTableHDU.from_columns([c1,c2])
                        newtbl.writeto(lc_path, overwrite=True)
                
                # The lcs of all the quadrants and energy bands are first aligned with each other and then split on SAA
                # This lcs list contains the time, rates and masks of all the quadrants and energy bands
                lcs = orbit.split_on_SAA(*orbit.align_data_with_time(time_arrs, rate_arrs, mask_arrs))
                
                for split in range(orbit.num_splits):
                    time_arr, rate_arr, mask_arr = lcs[split]
                    for i, ebin in enumerate(self.energy_bands.keys()):
                        lc[split][tbin, ebin].set_lc(
                            time_arr, 
                            rate_arr[i*4:(i+1)*4], 
                            mask_arr[i*4:(i+1)*4]
                        )   # Here 4 is the number of quadrants

                self.logger.debug(f"CZT LC splitting done for tbin: {tbin}")
        else:
            
            # If livetime correction is not applied, we directly bin the lcs using cztbindata
            # Rest procedure is same as above    
            self.logger.debug("Not applying livetime correction")
            for tbin in self.time_bins:
                
                time_arrs: list[npt.NDArray] = []
                rate_arrs: list[npt.NDArray] = []
                
                for ebin in self.energy_bands.keys():

                    lc_path = f"{orbit.result_dir}/lcs/{orbit.orbit}_{tbin}_{ebin}"
                    weights = f"{lc_path}_weights.evt"

                    if len(glob.glob(f"{lc_path}*.lc")) == 0:
                        subprocess.call(f"cztbindata inevtfile={orbit.quad_clean} mkffile={orbit.mkf} "
                        + f"badpixfile={orbit.quad_badpix} quadsToProcess=- badpixThreshold=0 "
                        + f"livetimefile={orbit.quad_livetime} outputtype=lc emin={self.energy_bands[ebin][0]} "
                        + f"emax={self.energy_bands[ebin][1]} generate_eventfile=yes timebinsize={tbin} "
                        + f"outfile={lc_path} outevtfile={weights} maskWeight=no rasrc=0.0 decsrc=0.0 "
                        + f"clobber=yes history=yes debug=no > /dev/null 2>&1", shell=True)
                        self.logger.info()
                        
                    for quad in self.quadrants:
                        if quad == 4: continue
                        with fits.open(f"{lc_path}_Q{quad}.lc", mode="readonly", memmap=False) as lc_hdu:   #type: ignore
                            time_arrs.append(lc_hdu[1].data['TIME'])        #type: ignore
                            rate_arrs.append(lc_hdu[1].data['RATE'])        #type: ignore
                
                lcs = orbit.split_on_SAA(*orbit.align_data_with_time(time_arrs, rate_arrs))
                
                for split in range(orbit.num_splits):
                    time_arr, rate_arr, mask_arr = lcs[split]
                    for i, ebin in enumerate(self.energy_bands.keys()):
                        lc[split][tbin, ebin].set_lc(
                            time_arr, 
                            rate_arr[i*4:(i+1)*4], 
                            mask_arr[i*4:(i+1)*4]
                        )
        
                self.logger.debug(f"CZT LC splitting done for {tbin}")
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

        quad_time, quad_energy = [], []
        for quad in range(4):
            quad_energy.append(qc_hdu[quad + 1].data["energy"]) #type: ignore
            quad_time.append(qc_hdu[quad + 1].data["time"]) #type: ignore

        hists = []
        time_arrs = []
        ebins = np.arange(self.emin, self.emax + self.ebin , self.ebin)

        for tbin, (trigger, last_trigger) in zip(self.time_bins, triggers):
            
            tmin = trigger - tbin * 50
            tmax = last_trigger + tbin * 50
            
            time_arr = np.arange(tmin, tmax + tbin, tbin)
            quad_hists = [np.histogram2d(quad_time[quad], quad_energy[quad], bins=(time_arr, ebins))[0] for quad in range(4)] # type: ignore

            time_arrs.append(time_arr)
            hists.append(quad_hists)
        
        return time_arrs, [ebins] * 4, hists
        
