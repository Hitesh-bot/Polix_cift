from Lightcurve import Lightcurve
from .Algorithm import Algorithm
import numpy as np
import numpy.typing as npt
import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.backends.backend_pdf import PdfPages
import sqlite3

from typing import TYPE_CHECKING
if TYPE_CHECKING:
    from logging import Logger

class Cumsum(Algorithm):
    
    def __init__(self, config, logger: "Logger"):
        self.id = 'EC'
        self.logger = logger
        self.db: str = config['db']
        self.far = config['Cumsum-far']
        self.timespan = config['Cumsum-timespan']
        self.orbit_window: int = config['Cumsum-orbit-window']
        con = sqlite3.connect(self.db, timeout=20)
        cur = con.cursor()
        cur.execute("CREATE TABLE IF NOT EXISTS cumsum_cutoffs ("
            + "\n\torbit TEXT,"
            + "\n\tsplit int,"
            + "\n\ttbin REAL,"
            + "\n\tebin int,"
            + "\n\tdet TEXT,"
            + "\n\tcutoff_A REAL,"
            + "\n\tcutoff_B REAL,"
            + "\n\tcutoff_C REAL,"
            + "\n\tcutoff_D REAL,"
            + "\n\tcutoff_S REAL,"
            + "\n\tPRIMARY KEY (orbit, split, tbin, ebin, det),"
            + "\n\tFOREIGN KEY (orbit) REFERENCES orbits)"
        )
        con.commit()
        cur.close()
        con.close()
    
    def get_neighbour_cutoffs(self, lc: Lightcurve) -> list[list]:
        """
        Get the cutoff rates of the neighbouring lightcurves, using the cumsum_cutoffs table
        We select the all orbits within +- self.orbit_window, and collect quadrantwise cutoffs for each SAA split

        Args:
            lc (Lightcurve): The lc object

        Returns:
            cutoffs (list[list]): A list for cutoffs for each quadrant, where for each quadrant
                we store a list of cutoffs of the neighbouring SAA splits
        """
        min_prev_orbit = str(int(lc.orbit) - self.orbit_window)
        max_next_orbit = str(int(lc.orbit) + self.orbit_window) 
        con = sqlite3.connect(self.db, timeout=20)
        cur = con.cursor()
        cmd = """SELECT orbit, split, cutoff_A, cutoff_B, cutoff_C, cutoff_D, cutoff_S 
            FROM cumsum_cutoffs WHERE orbit >= ? AND orbit <= ? AND tbin = ? AND ebin = ?
            AND det = ? ORDER BY orbit"""
        cur.execute(cmd, (min_prev_orbit, max_next_orbit, lc.tbin, lc.ebin, lc.det.id))
        rows = cur.fetchall()
        cutoffs = [[] for _ in range(5)]
        for row in rows:
            if row[0] == lc.orbit and row[1] == lc.split: continue
            for i in range(5):
                cutoffs[i].append(row[i+2])
        con.commit()
        cur.close()
        con.close()
        return cutoffs

    def save_cutoffs(self, lc: Lightcurve, cutoffs: npt.NDArray[np.float64]) -> None:
        """
        Saves the cutoff for the lightcurve object into the vumsum cutoffs table

        Args:
            lc (Lightcurve): The lc object
            cutoffs (npt.NDArray[np.float64]): cumsum cutoffs of the 5 quadrants
        """
        con = sqlite3.connect(self.db, timeout=20)
        cur = con.cursor()
        cmd = """INSERT OR REPLACE INTO cumsum_cutoffs (orbit, split, tbin, ebin, det, cutoff_A, cutoff_B, cutoff_C, cutoff_D, cutoff_S)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)"""
        values = [lc.orbit, lc.split, lc.tbin, lc.ebin, lc.det.id] + [cutoffs[i][0] for i in range(5)]
        cur.execute(cmd, values)
        con.commit()
        cur.close()
        con.close()
    
    def find_peaks(self, lc: Lightcurve) -> tuple[npt.NDArray[np.bool_], dict]:
        """
        Runs the Cumsum Algorithm on a Lightcurve

        Args:
            lc (Lightcurve): The lc object

        Returns:
            tuple (tuple[npt.NDArray[np.bool_], dict]): 
                Return a peak map of the quadrants of the lc
                and a dict of metadata, which contains -
                    cutoffs:the cumsum cutoffs, 
                    hists: distribution of the detrended lightcurves
        """
        confidence = 1.0 - lc.tbin * self.far / self.timespan
        rate_bin = 0.1
        cutoffs = np.zeros((lc.num_quads, 1))
        hists = []
        neighbour_cutoffs = self.get_neighbour_cutoffs(lc)
        for i in range(lc.num_quads):
            quad_lc = lc.detrended[i]
            mask = lc.mask[i]
            min_rate = np.min(quad_lc[~mask])
            max_rate = np.max(quad_lc[~mask])

            temp_bins = np.arange(min_rate, max_rate + rate_bin, rate_bin)
            rate_hist, rate_bins = np.histogram(quad_lc[~mask], bins=temp_bins, range=(min_rate, max_rate))
            cum_frac = np.cumsum(rate_hist) / np.sum(rate_hist)
            cut_index = np.searchsorted(cum_frac, confidence)
            
            if(cut_index == 0): cut_index = 1
            
            cut_findex = np.interp(confidence, cum_frac[cut_index-1:cut_index+1], [cut_index, cut_index+1])
            cut_rate = np.interp(cut_findex, [cut_index, cut_index+1], rate_bins[cut_index:cut_index+2])
            
            neighbour_cutoffs[i].append(cut_rate)
            cutoffs[i] = np.mean(neighbour_cutoffs[i])
            hists.append([rate_hist, rate_bins])
        
        peak_map = lc.detrended > cutoffs
        metadata = {'cutoffs': cutoffs, 'hists': hists}
        self.save_cutoffs(lc, cutoffs)

        return peak_map, metadata
    
    def plot(self, lc: Lightcurve, peak_map: npt.NDArray[np.bool_], metadata: dict, dets: list[int], pdf: PdfPages, title: str) -> None:
        
        try:
            cutoffs, hists = metadata["cutoffs"], metadata["hists"]
            fig, axs = plt.subplots(lc.num_quads, 2, figsize=(10, 10), sharex="col", sharey="row", width_ratios=[4, 1])
            axs: list[list[Axes]]
            fig.suptitle(title)
            for i in range(lc.num_quads):
                axs[i][0].plot(lc.time, lc.detrended[i], label=f"Quad {lc.quadnames[i]}")
                axs[i][0].scatter(lc.time[peak_map[i]], lc.detrended[i][peak_map[i]], s=8, color='r')
                axs[i][0].axhline(y=cutoffs[i], color='r', linestyle='--', label=f"cutoff")
                for det in dets:
                    axs[i][0].axvline(x=lc.time[det], color='g', linestyle='--')
                axs[i][0].set_xlim(lc.starttime, lc.endtime)
                axs[i][0].legend(loc=1, ncols=2, fontsize='x-small')

                axs[i][1].plot(hists[i][0], hists[i][1][:-1], drawstyle='steps-post')
                axs[i][1].axhline(y=cutoffs[i], color='r', linestyle='--', label=f"cutoff")
            
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)
            
        except Exception as e:
            self.logger.error(f"Error plotting cumsum for {lc}: {e}")
