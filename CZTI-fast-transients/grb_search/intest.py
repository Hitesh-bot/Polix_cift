import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits
import glob, os
import subprocess
import argparse
import pandas as pd
from astropy.table import Table, setdiff, vstack

file = 'templates/259638865_14.evt'
evt = fits.open(file)

#evt.info()
tbl = Table.read(evt['Q0'], format = 'fits')
time = np.array(tbl['Time'])
triggertime = 259638865
print(tbl[(time > triggertime - 300) & (time < triggertime + 300)])
clip = time[(time > triggertime - 300) & (time < triggertime + 300)]
print(clip)
binsize = 1
bins = np.arange(triggertime-300, triggertime+300+binsize, binsize)
hist = np.histogram(clip, bins)

y = hist[0]
x = hist[1][:-1]
fin = np.array(y)
plt.plot(x, y)
plt.show()
plt.hist(clip)

tbl = Table.read(evt['Q1'], format = 'fits')
time = np.array(tbl['Time'])
triggertime = 259638865
clip = time[(time > triggertime - 300) & (time < triggertime + 300)]
print(clip)
binsize = 1
bins = np.arange(triggertime-300, triggertime+300+binsize, binsize)
hist = np.histogram(clip, bins)

y = hist[0]
x = hist[1][:-1]
fin = fin + np.array(y)
plt.plot(x, y)

tbl = Table.read(evt['Q2'], format = 'fits')
time = np.array(tbl['Time'])
triggertime = 259638865
clip = time[(time > triggertime - 300) & (time < triggertime + 300)]
print(clip)
binsize = 1
bins = np.arange(triggertime-300, triggertime+300+binsize, binsize)
hist = np.histogram(clip, bins)

y = hist[0]
x = hist[1][:-1]
fin = fin + np.array(y)
plt.plot(x, y)

tbl = Table.read(evt['Q3'], format = 'fits')
time = np.array(tbl['Time'])
triggertime = 259638865
clip = time[(time > triggertime - 300) & (time < triggertime + 300)]
print(clip)
binsize = 1
bins = np.arange(triggertime-300, triggertime+300+binsize, binsize)
hist = np.histogram(clip, bins)

y = hist[0]
x = hist[1][:-1]
fin = fin + np.array(y)
plt.plot(x, y)
plt.grid()
plt.ylim(0,800)
plt.xlabel('Time')
plt.ylabel('Counts')
plt.title('Source evt')
#plt.savefig('evtest.png')
plt.show()

plt.figure()
plt.step(x, fin)
print(x, fin)
plt.grid()
plt.xlabel('Time')
plt.ylabel('Counts')
plt.title('Source evt')
plt.show()
#plt.savefig('evtest2.png')

# file = 'T90/259656600.0_1.5/czti/orbit/13456_1.5_V1.0/13456_1.5_V1.0_0.1_0_Q0.lc'
# lc = fits.open(file)

# print(lc['LIGHTCURVE'].data)
# time = lc['time']
# triggertime = 259656600
# idx = np.where((time > triggertime - 300) & (time < triggertime + 300))
# clip_t = time[idx[0]]
# rate = lc['rate']
# clip_r = rate[idx[0]]

#plt.plot(clip_t, clip_r)

# file = 'T90/259656600.0_1.5/czti/orbit/13456_1.5_V1.0/13456_1.5_V1.0_1.0_0_Q1.lc'
# lc = fits.getdata(file)

# time = lc['time']
# triggertime = 259656600
# idx = np.where((time > triggertime - 300) & (time < triggertime + 300))
# clip_t = time[idx[0]]
# rate = lc['rate']
# clip_r += rate[idx[0]]

# plt.plot(clip_t, clip_r)

# file = 'T90/259656600.0_1.5/czti/orbit/13456_1.5_V1.0/13456_1.5_V1.0_1.0_0_Q2.lc'
# lc = fits.getdata(file)

# time = lc['time']
# triggertime = 259656600
# idx = np.where((time > triggertime - 300) & (time < triggertime + 300))
# clip_t = time[idx[0]]
# rate = lc['rate']
# clip_r += rate[idx[0]]

# plt.plot(clip_t, clip_r)

# file = 'T90/259656600.0_1.5/czti/orbit/13456_1.5_V1.0/13456_1.5_V1.0_1.0_0_Q3.lc'
# lc = fits.getdata(file)

# time = lc['time']
# triggertime = 259656600
# idx = np.where((time > triggertime - 300) & (time < triggertime + 300))
# clip_t = time[idx[0]]
# rate = lc['rate']
# clip_r += rate[idx[0]]

# plt.figure()
# plt.step(clip_t, clip_r)
# plt.grid()
# plt.xlabel('Time')
# plt.ylabel('Counts')
# plt.title('Processed lc')
# # plt.savefig('evtest3.png')