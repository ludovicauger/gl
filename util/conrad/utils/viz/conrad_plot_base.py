#!/usr/bin/python -Wall
# $ echo -e "100 0 40\n0 -22 0\n0 0 -1"| ./myplot.py

import sys
import pylab
import numpy 
import matplotlib
import os.path
# See http://doc.astro-wise.org/matplotlib.html
# http://matplotlib.sourceforge.net/api/pyplot_api.html?highlight=pcolor#matplotlib.pyplot.pcolor
#
scriptname=os.path.basename(sys.argv[0])
#print(scriptname)
if(not (scriptname in ("conrad_plot_dbz","conrad_plot_vr","conrad_plot_pix","conrad_plot_any","conrad_plot_flag"))):
    print >> sys.stderr, sys.argv[0] +" cannot be used directly, see source for instructions."
    sys.exit(1)

ifname = '-' # Read from standard input
if len(sys.argv) >= 2: ifname = sys.argv[1] # Read from file

if (ifname == "-"):
    print >> sys.stderr, "Reading stdin..."
    ifhandle = sys.stdin
else:
    try:
        ifhandle = open(ifname, 'r')
        print >> sys.stderr, "Reading: " + ifname 
    except:
        print >> sys.stderr, "Couldn't open \"" + ifname + "\" for read."
        sys.exit(1)
c=ifhandle

# if using imshow()
b=numpy.loadtxt(c)

# For pcolor(), to get the correct direction:
#a=numpy.loadtxt(c)
#b=pylab.flipud(a)

maxval,minval = b.max(),b.min()
cmap=None

if(scriptname == "conrad_plot_dbz"):
    #norm=matplotlib.colors.Normalize(vmin=-40, vmax=70, clip=False)
    norm=matplotlib.colors.Normalize(vmin=-40, vmax=70, clip=False)

    # See conradReflVals2dBZ in conrad_conv.F90 to understand this:
    b[b <= -100.]=None # mapped from clutter
    b[b == 200.]=None # mapped from imiss
    b[b == 300.]=None # mapped from is_nodata

elif(scriptname == "conrad_plot_vr"):
	norm=None
	cmap="RdYlBu"
	b[b>=99.8] = None
	b[b<=-99.8] = None
elif(scriptname == "conrad_plot_pix"):
    norm=None
    b[b < 0]=None
elif(scriptname == "conrad_plot_flag"):
    #norm=matplotlib.colors.Normalize(vmin=0, vmax=None, clip=False)
    #norm=matplotlib.colors.Normalize(vmin=0, vmax=32, clip=False)
    #norm=matplotlib.colors.Normalize(vmin=0, vmax=65536, clip=False)
    norm=matplotlib.colors.LogNorm(vmin=1, vmax=65536, clip=False)
    b[b <= 0]=None
else:
    norm=None

xlim,ylim = b.shape

print("dimension: %sx%s (rows x cols)" %(xlim,ylim))

pylab.figure()
#pylab.xlim(xmin=0,xmax=xlim)
#pylab.ylim(ymin=0,ymax=ylim)
pylab.title('Array maxval=%s, minval=%s' % (maxval,minval))

# note: pcolor plots the opposite direction of imshow
#pylab.pcolor(b,cmap=None,norm=norm)

#pylab.imshow(b)
#interpolation='nearest'
#pylab.imshow(b,cmap=cmap,norm=norm, origin='upper', interpolation=None)
# Using "interpolation=None" gives default interpolation, while 'nearest' gives the most pixel-by-pixel like plot
pylab.imshow(b,cmap=cmap,norm=norm, origin='upper', interpolation='nearest')
pylab.colorbar()

if(scriptname == "conrad_plot_vr"):
    pylab.clim(-63.8, 63.8)
    #pylab.clim(-15, 15)
	

if (ifname == '-'): 
    fname="stdin"
    print >> sys.stderr, "Launching viewer..."
    pylab.show()

else: 
    #fname=ifname.rsplit( ".", 1)[0]
    fname="%s.png" % ifname.replace(".", "_")
    print >> sys.stderr, "Saving:  " + fname 
    pylab.savefig(fname, dpi=None, facecolor='w', edgecolor='w',
                  orientation='portrait', papertype=None, format="png",
                  transparent=False)

