from Lightcurve import Lightcurve
from .Algorithm import Algorithm
import numpy as np
import numpy.typing as npt
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.axes import Axes
import ctypes
import os

from typing import TYPE_CHECKING
if TYPE_CHECKING:
    from logging import Logger

lib = ctypes.CDLL(os.path.dirname(__file__)+"/sumt.so")
lib.run_sumt.argtypes = (ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_bool), ctypes.c_int, ctypes.c_double, ctypes.c_double)
lib.run_sumt.restype = ctypes.POINTER(ctypes.c_int)

class SumThreshold(Algorithm):
    
    def __init__(self, config, logger: "Logger"):
        self.id = 'ES'
        self.logger = logger
    
    def sum_threshold(self, lc: npt.NDArray[np.float64], mask: npt.NDArray[np.bool_], threshold: float) -> npt.NDArray[np.int32]:
        seq = [2**i for i in range(1, 9)]
        past_flags = np.zeros_like(lc, dtype=int)
        for m in seq:
            if m > len(lc):
                break
            curr_flags = np.copy(past_flags)
            z = 0
            count = 0
            for i in range(len(lc)):
                if count >= m and z >= (count * threshold):
                    curr_flags[i-m: i][~mask[i-m:i]] = 1
                if mask[i] == 0 and past_flags[i] == 0:
                    z += lc[i]
                    count += 1
                if i >= m and mask[i-m] == 0 and past_flags[i-m] == 0:
                    z -= lc[i-m]
                    count -= 1
            past_flags = curr_flags
        return past_flags

    def run_sum_threshold(self, lc: npt.NDArray[np.float64], mask: npt.NDArray[np.bool_]) -> npt.NDArray[np.int32]:
        """
        Runs the Sum Threshold Algorithm on one quadrant.

        Args:
            lc (npt.NDArray[npt.float64]): The detrended lightcurve array
            mark (npt.NDArray[np.bool_]): The mask array for this lightcurve. mask = True => bad data

        Return:
            flags (bpt.NDArray[np.int32]): The sum of flag arrays that are obtained after 
                running sumt with increasing thresholds
        """
        med = np.median(lc)
        mad = np.median(np.abs(lc - med))

        curr_factor = 3
        flag_arrays = []

        while True:

            threshold = med + curr_factor * mad
            curr_flag = self.sum_threshold(lc, mask, threshold)   #type: ignore
            flag_arrays.append(curr_flag)
            curr_factor += 2
            
            if np.sum(curr_flag) == 0:
                break

            if len(flag_arrays) > 2 and np.array_equal(flag_arrays[-1], flag_arrays[-2]):
                break
        
        return np.sum(np.array(flag_arrays), axis=0)

    def run_sum_threshold_c(self, lc: npt.NDArray[np.float64], mask: npt.NDArray[np.bool_]) -> npt.NDArray[np.int32]:
        
        # Easier to calculate these here than in the C++ code
        length = len(lc)
        med = np.median(lc)
        mad = np.median(np.abs(lc - med))
        
        # Convert to contiguous arrays
        # and get pointers to the data, and convert to ctypes
        lc = np.ascontiguousarray(lc, dtype=np.float64)
        mask = np.ascontiguousarray(mask, dtype=bool)
        lc_ptr = lc.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        mask_ptr = mask.ctypes.data_as(ctypes.POINTER(ctypes.c_bool))
        
        # See sumt.cpp for the C++ code
        res = lib.run_sumt(lc_ptr, mask_ptr, length, med, mad)
        result = np.ctypeslib.as_array(res, shape=(length,)).copy()
        lib.free_res(res)
        
        return result
    
    
    def find_peaks(self, lc: Lightcurve) -> tuple[npt.NDArray[np.bool_], dict]:
        """
        Runs the TopN Algorithm on a Lightcurve

        Args:
            lc (Lightcurve): The lc object

        Returns:
            tuple (tuple[npt.NDArray[np.bool_], dict]): 
                Return a peak map of the quadrants of the lc
                and a dict of metadata, which contains -
                    cutoffs:the cumsum cutoffs, 
        """
        flag_quad = np.zeros_like(lc.detrended, dtype=int)
        for quad in range(lc.num_quads):
            # flag_quad[quad] = self.run_sum_threshold(lc.detrended[quad], lc.mask[quad])
            flag_quad[quad] = self.run_sum_threshold_c(lc.detrended[quad], lc.mask[quad])
        
        sum_flags = np.sum(flag_quad, axis=0)
        flag_quad[:, sum_flags == np.max(flag_quad, axis=0)] = 0
        # flag_quad[:, sum_flags < 2] = 0

        peak_map = flag_quad > 1
        metadata = {'flag_quad': flag_quad}
        return peak_map, metadata
    
    def plot(self, lc: Lightcurve, peak_map: npt.NDArray[np.bool_], metadata: dict, dets: list[int], pdf: PdfPages, title: str) -> None:
        
        try:
            flag_quad = metadata["flag_quad"]
            fig, axs = plt.subplots(lc.num_quads, 1, figsize=(10, 10), sharex=True)
            axs: list[Axes]
            fig.suptitle(title)
            for i in range(lc.num_quads):
                axs[i].plot(lc.time, lc.detrended[i], label=f"Quad {lc.quadnames[i]}")
                axs[i].scatter(lc.time[peak_map[i]], lc.detrended[i][peak_map[i]], s=8, color='r')
                axs[i].scatter(lc.time[flag_quad[i] == 1], lc.detrended[i][flag_quad[i] == 1], s=8, color='purple')
                for det in dets:
                    axs[i].axvline(x=lc.time[det], color='g', linestyle='--')
                axs[i].set_xlim(lc.starttime, lc.endtime)
                axs[i].legend(loc=1, ncols=2, fontsize='x-small')
            
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)
            
        except Exception as e:
            self.logger.error(f"Error in plotting SumThreshold: {e}")
