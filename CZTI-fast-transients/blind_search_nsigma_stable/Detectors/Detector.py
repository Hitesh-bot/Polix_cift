from typing import TYPE_CHECKING
if TYPE_CHECKING:
    from Orbit import Orbit
    from logging import Logger
from Lightcurve import Lightcurve

class Detector:

    def __init__(self, logger: "Logger") -> None:
        self.id: str
        self.time_bins: list[float]
        self.energy_bands: dict[int, list[float]]
        self.quadrants: list[int]
        self.quadnames: list[str]
        self.cutoff: int
        self.emin: int
        self.emax: int
        self.ebin: int
        self.logger: "Logger"
    
    def get_binned_lc(self, orbit: "Orbit") -> list[dict[tuple[float, int], Lightcurve]]:
        """
        Get the binned lightcurves for each time bin and energy band, for each SAA split
        
        Args:
            orbit (Orbit): object
        
        Returns:
            lc (list[dict[tuple[float, int], Lightcurve]]) : list of dictionaries for each SAA split, 
            each dictionary contains the lightcurve objects for each time bin and energy band
        """
        assert False, "NotImplemented"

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
        assert False, "NotImplemented"