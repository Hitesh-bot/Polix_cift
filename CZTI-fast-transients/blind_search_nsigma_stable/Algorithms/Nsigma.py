from Lightcurve import Lightcurve
from .Algorithm import Algorithm
import numpy as np
import numpy.typing as npt
from astropy.stats import sigma_clipped_stats
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.axes import Axes

from typing import TYPE_CHECKING
if TYPE_CHECKING:
    from logging import Logger

class Nsigma(Algorithm):
    
    def __init__(self, config, logger: "Logger"):
        self.id = 'EN'
        self.logger = logger
        self.N = config['Nsigma-N']
    
    def find_peaks(self, lc: Lightcurve) -> tuple[npt.NDArray[np.bool_], dict]:
        """
        Runs the Nsigma Algorithm on a Lightcurve

        Args:
            lc (Lightcurve): The lc object

        Returns:
            tuple (tuple[npt.NDArray[np.bool_], dict]): 
                Return a peak map of the quadrants of the lc
                and a dict of metadata, which contains -
                    cutoffs:the cumsum cutoffs, 
        """
        cutoffs = np.zeros((lc.num_quads, 1))
        for i in range(lc.num_quads):
            stats = sigma_clipped_stats(lc.detrended[i], mask=lc.mask[i], sigma=5, maxiters=3)
            cutoffs[i] = stats[0] + self.N * stats[2]
        peak_map = lc.detrended > cutoffs
        metadata = {'cutoffs': cutoffs}
        return peak_map, metadata
    
    def plot(self, lc: Lightcurve, peak_map: npt.NDArray[np.bool_], metadata: dict, dets: list[int], pdf: PdfPages, title: str) -> None:
        
        try:
            cutoffs = metadata["cutoffs"]
            fig, axs = plt.subplots(lc.num_quads, 1, figsize=(10, 10), sharex=True)
            axs: list[Axes]
            fig.suptitle(title)
            for i in range(lc.num_quads):
                axs[i].plot(lc.time, lc.detrended[i], label=f"Quad {lc.quadnames[i]}")
                axs[i].scatter(lc.time[peak_map[i]], lc.detrended[i][peak_map[i]], s=8, color='r')
                axs[i].axhline(y=cutoffs[i], color='r', linestyle='--', label=f"cutoff") # type: ignore
                for det in dets:
                    axs[i].axvline(x=lc.time[det], color='g', linestyle='--')
                axs[i].set_xlim(lc.starttime, lc.endtime)
                axs[i].legend(loc=1, ncols=2, fontsize='x-small')
            
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)
        
        except Exception as e:
            self.logger.error(f"Error in plotting Nsigma: {e}")
            
