#!/usr/bin/env python

import os, numpy, matplotlib, matplotlib.pyplot

datafile1 = 'TransFPISR.dat'
datafile2 = 'TransFPinterp.dat'
plotfile = 'plot.png'

fig = matplotlib.pyplot.figure() # a new canvas
ax1 = fig.add_subplot(2,1,1) # rows,columns,count # a new figure
ax2 = fig.add_subplot(2,1,2) # rows,columns,count # a new figure
data1 = numpy.genfromtxt(datafile1,skip_header=1) # load the data
data2 = numpy.genfromtxt(datafile2,skip_header=1)#,unpack=True) # load the data
print 'data1.shape = ',data1.shape
print 'data2.shape = ',data2.shape

TA = data1[0:441]
TB = data1[441:882]
f1 = data1[882:]

ax1.plot(f1*1e-9,TA)
ax1.plot(f1*1e-9,TB)

TA_interp = data2[0,:]
TB_interp = data2[1,:]
f2        = data2[2,:]

ax2.plot(f2*1e-9,TA_interp*1.e-4)
ax2.plot(f2*1e-9,TB_interp*1.e-4)

ax1.set_title('file: '+datafile1,fontsize=6)
ax1.set_xlabel('frequency [GHz]',fontsize=6)
ax1.set_ylabel('transmission [a.u.]',fontsize=6)

ax2.set_title('file: '+datafile2,fontsize=6)
ax2.set_xlabel('frequency [GHz]',fontsize=6)
ax2.set_ylabel('transmission [a.u.]',fontsize=6)

for l in ax1.get_xticklabels(): l.set_fontsize(6)
for l in ax1.get_yticklabels(): l.set_fontsize(6)
for l in ax2.get_xticklabels(): l.set_fontsize(6)
for l in ax2.get_yticklabels(): l.set_fontsize(6)

fig.savefig(plotfile,dpi=300) # generate outputfile
os.system('xv '+plotfile) # display result
