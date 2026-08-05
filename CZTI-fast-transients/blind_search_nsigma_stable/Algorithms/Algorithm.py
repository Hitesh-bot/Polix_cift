import sqlite3
import os
from Orbit import Orbit
from Lightcurve import Lightcurve
import numpy as np
import numpy.typing as npt
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from typing import TYPE_CHECKING
from utils import list_to_str
from slack_bot import cift_message

if TYPE_CHECKING:
    from logging import Logger


class Algorithm:
    """
    Base Algorithm class for finding events in an orbit.
    Provides the common implementation of all algorithms that run on a binned lc
    """

    def __init__(self, config: dict, logger: "Logger") -> None:
        self.id: str
        self.logger: Logger

    def create_event(
        self,
        triggertime,
        detector,
        orbit,
        tbin,
        total_significance,
        band_significance,
        det_quad,
        bad_quad,
      #  peak_maps_sum_value 
    ) -> list:
        """
        Creates an event (i.e., structures all the event data into the database format)
        """

        if not isinstance(total_significance, float):
            total_significance = total_significance.item()
        for i, sig in enumerate(band_significance):
            if not isinstance(sig, float):
                band_significance[i] = round(sig.item(), 2)
            else:
                band_significance[i] = round(sig, 2)

        for b, band_quad in enumerate(det_quad):
            det_quad[b] = "".join(band_quad)

        for b, band_quad in enumerate(bad_quad):
            bad_quad[b] = "".join(band_quad)

        triggertime = round(triggertime, 2)
        eventid = f"{self.id}{detector}{triggertime}"
        event = [eventid, triggertime, orbit, tbin, round(total_significance, 2)]

        event.append(list_to_str(band_significance))
        event.append(list_to_str(det_quad))
        event.append(list_to_str(bad_quad))

        return event

    def find_peaks(self, lc: Lightcurve) -> tuple[npt.NDArray[np.bool_], dict]:
        """
        The actual algorithm function that runs independently on a Lightcurve object.

        Args:
            lc (Lightcurve): lightcurve object

        Returns:
            tuple (tuple[npt.NDArray[np.bool_], dict]): A tuple of
                - peakmap (npt.NDArray[np.bool_]) : A 2d array of size (num_quads, num_bins)
                - metadata (dict): A dict containing other relevant stuff about the lightcurve,
                that is later required in the self.plot(...). See the derived classes for details
        """
        assert False, "NotImplemented"

    def plot(
        self,
        lc: Lightcurve,
        peak_map: npt.NDArray[np.bool_],
        metadata: dict,
        dets: list[int],
        pdf: PdfPages,
        title: str,
    ) -> None:
        """
        This function plots all the details of the running of the algorithm on the lightcurve,
        as a page in the pdf. It plots all the detections as well as other metadata
        that the algorithm passes down in self.find_peaks(...). See the derived classes for details
        """
        assert False, "NotImplemented"

    def run(self, orbit: Orbit, plot: bool = False):
        """
        This function runs the Algorithm on all the Detectors, SAA splits, time bins,
        energy bands, and quadrants. The quadrants are handled in self.find_peaks(...),
        which return a peak map.

        Co-incident peaks are then found within the quadrants and energy bands,
        and a cutoff is applied for a peak to be an event.

        The stats for these events are then calculated using the lc objects.
        Bad quadrants are then removed from the detected quadrants, and the cutoff
        condition is re-evaluated. Finally, if the event clears the threshold,
        the event is appended to the orbit's event list, and the events are plotted.

        NOTE: All the detectors, SAA splits and time bins are treated independently.
        """

        self.logger.info(f"Running {self.__class__.__name__} algorithm")
        cift_message(
            f"Orbit {orbit.orbit}: Running {self.__class__.__name__} algorithm"
        )
        events_arr = []
        if plot:
            os.makedirs(
                f"{orbit.result_dir}/plots/{self.__class__.__name__}", exist_ok=True
            )

        for d, det in enumerate(orbit.dets):

            for split in range(orbit.num_splits):

                for tbin in det.time_bins:
                    peak_maps = []
                    metadatas = []
                    for ebin in det.energy_bands.keys():
                        peak_map, metadata = self.find_peaks(
                            orbit.lc[d][split][tbin, ebin]
                        )
                        peak_maps.append(peak_map)
                        self.logger.debug(f"Pre-Algorithm {self.id}: Obtained peak_map shape: {peak_map.shape} :: {peak_map}")
                        metadatas.append(metadata)
                    peak_maps = np.array(peak_maps)
                    
                    # Calculate sum of peak_maps across quadrants for each energy band and time bin
                    # Shape: (num_energy_bands, num_time_bins)
                    peak_maps_sum = np.sum(peak_maps, axis=1)
                    self.logger.debug(f"Algorithm {self.id}: Calculated peak_maps_sum shape: {peak_maps_sum.shape} :: {peak_maps_sum}")
                    
                    peakinds = np.where(np.sum(peak_maps, axis=(0, 1)) >= det.cutoff)[0]
                    for ind in peakinds:

                        trig_time = 0
                        band_significance = []
                        det_quad = []
                        bad_quad = []
                        for i, ebin in enumerate(det.energy_bands.keys()):
                            trig_time, sig, bad_quad_band = orbit.lc[d][split][tbin, ebin].get_stats(ind)
                            band_significance.append(np.sqrt(np.sum(sig**2)))
                            det_quad_band = np.array(det.quadnames)[
                                peak_maps[i, :, ind]
                            ]

                            good_quad_band = []
                            for quad in det_quad_band:
                                if quad not in bad_quad_band:
                                    good_quad_band.append(quad)

                            det_quad.append(good_quad_band)
                            bad_quad.append(bad_quad_band)

                        if sum([len(q) for q in det_quad]) < det.cutoff:
                            continue

                        total_significance = np.sqrt(
                            np.sum(np.array(band_significance) ** 2)
                        )

                        event = self.create_event(
                            trig_time,
                            det.id,
                            orbit.orbit,
                            tbin,
                            total_significance,
                            band_significance,
                            det_quad,
                            bad_quad,
                        )
                        
                        # Calculate sum of peak_maps for this specific index across all energy bands
                        peak_maps_sum_value = peak_maps_sum[:, ind].tolist()
                        self.logger.debug(f"Algorithm {self.id}: Calculated peak_maps_sum for event {event[0]}: {peak_maps_sum_value}")
                        
                        event.append(str(peak_maps_sum_value))

                        events_arr.append(event)

                    if plot:
                        pdf = PdfPages(
                            f"{orbit.result_dir}/plots/{self.__class__.__name__}/{self.id}{det.id}_{split}_{tbin}.pdf"
                        )
                        for ebin in det.energy_bands.keys():
                            lc = orbit.lc[d][split][tbin, ebin]
                            self.plot(
                                lc,
                                peak_maps[ebin],
                                metadatas[ebin],
                                list(peakinds),
                                pdf,
                                f"{self.id}{det.id}_{split}_{tbin}_{lc.erange}",
                            )
                        pdf.close()


        orbit.events.extend(events_arr)
        

