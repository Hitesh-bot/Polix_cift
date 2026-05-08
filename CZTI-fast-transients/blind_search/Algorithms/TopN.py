from Lightcurve import Lightcurve
from .Algorithm import Algorithm
import numpy as np
import numpy.typing as npt
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.axes import Axes

from typing import TYPE_CHECKING
if TYPE_CHECKING:
    from logging import Logger

class TopN(Algorithm):
    
    def __init__(self, config, logger: "Logger"):
        self.id = 'ET'
        self.logger = logger
        self.N = config['TopN-N']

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
        quad_lcs = lc.detrended
        sorted_indices = np.argsort(quad_lcs, axis=1)[:, ::-1]
        peak_map = np.zeros_like(quad_lcs, dtype=bool)
        for i in np.arange(quad_lcs.shape[0]):
            ind = sorted_indices[i][~lc.mask[i][sorted_indices[i]]][:self.N]
            peak_map[i][ind] = True
        return peak_map, {}
    
    def plot(self, lc: Lightcurve, peak_map: npt.NDArray[np.bool_], metadata: dict, dets: list[int], pdf: PdfPages, title: str) -> None:
        
        try:
            fig, axs = plt.subplots(lc.num_quads, 1, figsize=(10, 10), sharex=True)
            axs: list[Axes]
            fig.suptitle(title)
            for i in range(lc.num_quads):
                axs[i].plot(lc.time, lc.detrended[i], label=f"Quad {lc.quadnames[i]}")
                axs[i].scatter(lc.time[peak_map[i]], lc.detrended[i][peak_map[i]], s=8, c='r', label=f"Top {self.N}")
                for det in dets:
                    axs[i].axvline(x=lc.time[det], color='g', linestyle='--')
                axs[i].set_xlim(lc.starttime, lc.endtime)
                axs[i].legend(loc=1, ncols=2, fontsize='x-small')
            
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)

        except Exception as e:
            self.logger.error(f"Error in plotting TopN: {e}")