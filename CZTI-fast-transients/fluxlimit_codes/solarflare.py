from datetime import datetime, timedelta
import matplotlib.pyplot as plt
import argparse
from astropy.visualization import time_support
from sunpy import timeseries as ts
from sunpy.net import Fido
from sunpy.net import attrs as a

if __name__ == "__main__":
    
    parser = argparse.ArgumentParser(
        description="""
        For a transient with temporal and spatial parameters given, estimates if the transient
        is visible or earth occulted, then generates light curves and finally if there is no 
        detection calculates the upper limit on the transient flux.
        """
    )
    
    parser.add_argument(
        "time", help="Pulse arrival time in UTC eg 2017-01-01T00:00:00", type=str
    )

    parser.add_argument(
        "outname",
        type=str,
        help="Name of the directory in which output files are stored eg FRB180204",
    )
    
    parser.add_argument(
        "--work_dir",
        help="Full path to the working directory, default=/home/czti/transient_search/",
        type=str,
        default="/home/czti/transient_search/",
    )
    
    # Enable time support for matplotlib
    time_support()
    args = parser.parse_args()
    
    given_time_str = args.time
    
    try:
        given_time = datetime.strptime(given_time_str, '%Y-%m-%dT%H:%M:%S.%f')
    except ValueError:
        given_time = datetime.strptime(given_time_str, '%Y-%m-%dT%H:%M:%S')
    
    start_time = given_time - timedelta(hours=2)
    end_time = given_time + timedelta(hours=2)

    # Convert times to strings in the required format
    tstart = start_time.strftime('%Y-%m-%d %H:%M')
    tend = end_time.strftime('%Y-%m-%d %H:%M')

    # Search and fetch the data within the calculated time range
    result = Fido.search(a.Time(tstart, tend), a.Instrument("XRS"), a.Resolution("flx1s"))
    data = Fido.fetch(result)

    # Read the time series data from the fetched files
    ts_list = [ts.TimeSeries(file) for file in data]

    # Filter the time series data to the desired time range
    filtered_ts_list = [ts_data.truncate(start_time, end_time) for ts_data in ts_list]

    # Create a plot for each time series
    fig, axes = plt.subplots(len(filtered_ts_list), 1, sharex=True, figsize=(10, 8))

    for i, ts_data in enumerate(filtered_ts_list):
        ts_data.plot(axes=axes[i])
        axes[i].axvline(given_time, color='grey', linestyle='--', linewidth=1)

    # Add a title and labels
    axes[0].set_title(f'XRS Instrument Data ±2 Hours from {given_time_str}')
    axes[-1].set_xlabel('Time')
    
    # Show the plot
    plt.tight_layout()
    plt.savefig(f"{args.work_dir}/{args.outname}/Products/solarflare.png")
    plt.show()
