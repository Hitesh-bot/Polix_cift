# polix/POLIXSumThreshold.py

"""
POLIX flavour of the CIFT SumThreshold algorithm.

Everything -- the flagging kernel (Algorithms/sumt.cpp), the
quadrant-coincidence rule in find_peaks(), the plotting, the
'ES' event-id prefix -- is inherited unchanged from
Algorithms.SumThreshold. Only the way the MAD threshold is
estimated is overridden.

WHY THIS SUBCLASS EXISTS
------------------------

CIFT computes the SumThreshold detection threshold as

    med = np.median(lc)
    mad = np.median(np.abs(lc - med))
    threshold = med + curr_factor * mad          # curr_factor = 3, 5, 7, ...

over the *entire* detrended array, masked bins included.

For CZTI that is harmless: Orbit.split_on_SAA() cuts the orbit
at every SAA passage, so a split never contains a stretch of
dead time long enough for utils.median_filter() to run out of
unmasked samples.

A POLIX pointing is a single ~24 hr window containing SAA
passages and payload-off stretches -- about 17% of this file.
Inside those, median_filter()'s sliding window holds no
unmasked samples at all and returns NaN, so
Lightcurve.detrend() produces NaN in `detrended`. A single NaN
makes np.median() return NaN, so med and mad are NaN, so the
C++ comparison `z >= cnt * threshold` is false everywhere and
SumThreshold silently reports ZERO detections over the whole
pointing.

The fix is to estimate med and mad from the bins that actually
carry data. This is exactly equivalent to CIFT's version
whenever nothing is masked and nothing is NaN, which is why it
is safe to inherit the rest verbatim.

NOTE: the class is deliberately still called SumThreshold.
Algorithm.run() writes its plots to
    {result_dir}/plots/{self.__class__.__name__}/
so keeping the name means the POLIX run produces exactly the
same product tree as a CZTI run.
"""

import numpy as np
import numpy.typing as npt

import ctypes

from Algorithms.SumThreshold import SumThreshold as CIFTSumThreshold
from Algorithms.SumThreshold import lib


class SumThreshold(CIFTSumThreshold):

    # =================================================
    # ROBUST MEDIAN / MAD
    # =================================================

    def _med_mad(
        self,
        lc: npt.NDArray[np.float64],
        mask: npt.NDArray[np.bool_]
    ) -> tuple[float, float]:
        """
        Median and median absolute deviation of the good bins.

        Args:
            lc (npt.NDArray[np.float64]): detrended lightcurve of one quadrant
            mask (npt.NDArray[np.bool_]): mask array, True => bad bin

        Returns:
            tuple[float, float]: (median, MAD) over unmasked finite bins.
            Falls back to (0.0, 0.0) if the quadrant has no good bins,
            which makes the threshold 0 and flags nothing -- the same
            outcome as an all-masked quadrant in CIFT.
        """

        good = (~mask) & np.isfinite(lc)

        if not np.any(good):
            return 0.0, 0.0

        samples = lc[good]

        med = float(np.median(samples))

        mad = float(np.median(np.abs(samples - med)))

        return med, mad

    # =================================================
    # PYTHON IMPLEMENTATION
    # =================================================

    def run_sum_threshold(
        self,
        lc: npt.NDArray[np.float64],
        mask: npt.NDArray[np.bool_]
    ) -> npt.NDArray[np.int32]:
        """
        Reference (slow) implementation, kept in step with the C++ one.
        See Algorithms.SumThreshold.run_sum_threshold for the original.
        """

        med, mad = self._med_mad(lc, mask)

        # Masked bins are never summed by sum_threshold(), but they must
        # not be NaN either -- np.copy of a NaN propagates through the
        # bookkeeping arrays.
        clean = np.where(np.isfinite(lc), lc, 0.0)

        curr_factor = 3
        flag_arrays = []

        while True:

            threshold = med + curr_factor * mad
            curr_flag = self.sum_threshold(clean, mask, threshold)  # type: ignore
            flag_arrays.append(curr_flag)
            curr_factor += 2

            if np.sum(curr_flag) == 0:
                break

            if len(flag_arrays) > 2 and np.array_equal(flag_arrays[-1], flag_arrays[-2]):
                break

        return np.sum(np.array(flag_arrays), axis=0)

    # =================================================
    # C++ IMPLEMENTATION
    # =================================================

    def run_sum_threshold_c(
        self,
        lc: npt.NDArray[np.float64],
        mask: npt.NDArray[np.bool_]
    ) -> npt.NDArray[np.int32]:
        """
        Same as Algorithms.SumThreshold.run_sum_threshold_c, but with
        med/mad taken over the good bins only. The C++ routine itself
        (Algorithms/sumt.so) is untouched.
        """

        length = len(lc)

        med, mad = self._med_mad(lc, mask)

        # NaN bins are always masked by Lightcurve.detrend(), so the C++
        # running sum never touches them; zero them anyway so the array
        # handed across the ctypes boundary is finite.
        lc = np.ascontiguousarray(
            np.where(np.isfinite(lc), lc, 0.0), dtype=np.float64
        )
        mask = np.ascontiguousarray(mask, dtype=bool)

        lc_ptr = lc.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        mask_ptr = mask.ctypes.data_as(ctypes.POINTER(ctypes.c_bool))

        res = lib.run_sumt(lc_ptr, mask_ptr, length, med, mad)
        result = np.ctypeslib.as_array(res, shape=(length,)).copy()
        lib.free_res(res)

        return result
