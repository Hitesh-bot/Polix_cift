## Readme

Schema for **orbits** table
 - orbit_name
 - obsid
 - data path
 - lc path
 - starttime
 - endtime
 - saa_windows
 - time_bins_czti
 - energy_bins_czti
 - good quadrants_czti
 - time_bins_veto
 - energy_bins_veto
 - good_quadrants_veto
 

Schema for **events** table
 - eventid
 - triggertime (- or maybe a range)
 - orbit
 - time_bin
 - energy_band
 - quads
 - lc_path
 - t90
 - bkg_rate
 - ...

Flowchart of processing 
 - Pipeline -> QC
 - LC
   - QC -> BINDATA -> LC
   - BINDATA 0.016 -> All LC

make_detrended_lc
  - everyrhing is band and tbin wise
  - getbin_lcs
    - getlc_clean
      - data from LC file
      - get_trend
        - same threshold on lc as cpm
        - filter, clip
      - subtract trend
    - SAA
  - get_vetocount
    - data from QC
    - align it??
  - veto_lc_binning
    - bin it
  - getvetobin_lcs
    - getvetowindows
      - threshold on - cpm rate
      - filterwindows - do not remove windows < 0.5 sec
      - clipwindows - after clipping minclip from left and right the number of bins in good window > minwidth
    - get_trend_veto
      - savgol, median
