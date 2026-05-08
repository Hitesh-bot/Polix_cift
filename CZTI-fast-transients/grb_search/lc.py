from astropy.io import fits
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table

path = 'data/processed/local_level2/20220611_A10_071T37_9000005180_level2/czti/orbit/36258_V1.0/36258_V1.0_1.0_0_Q0_detrended.fits'
lc = fits.open(path)
table = Table.read(lc, format = 'fits', hdu = 1)
print(table)

cts = table[(table['time'] > 392742746.0 - 50) & (table['time'] < 392742746.0 + 50)]['countrate']
time = table[(table['time'] > 392742746.0 - 50) & (table['time'] < 392742746.0 + 50)]['time']
plt.plot(time, cts)
plt.show()