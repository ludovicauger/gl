# This script plots time series of mean experiment, mean and rms of differences between 
# analyses and/or forecasts, for a set of predefined regions.
# It uses the output of ainc_dexp_calc.py.

# Calling method:

#   ainc_dexp_plot.py exp expwhat ctl ctlwhat firstcycle lastcycle parameters levtypes levbottom levtop

# where

#   exp                    experiment id, with just a simple name, e.g.
#                             fkl0, 1112, 0030, era15, era40, ei, oper
#                          or class/expver/stream e.g.
#                             ei/1422/oper, e2/1590/enda, rd/fklv/enda
#   expwhat                string indicating what kind of fields to use, e.g.
#                            an    = analysis
#                            4v    = 4d variational analysis
#                            fc03  =  3h forecast (e.g., background for ERA-Interim)
#                            fc24  = 24h forecast 
#                            fc120 = 120h forecast 
#                            dc    = ERA-40 daily climatology
#   ctl                    as exp, but for the control
#   ctlwhat                as expwhat, but for the control
#   firstcycle             first analysis or forecast valid date and time, e.g. 1989010100   
#   lastcycle              last analysis or forecast valid date and time
#   parameters             Put "ALL" to get all parameters found. Otherwise, e.g. "T/U/V"
#     (separated by /)
#   levtypes               for example: ml/sfc/pl
#     (separated by /)
#   levbottom              lowest level -- enter 'None' if sfc
#   levtop                 highest level -- enter 'None' if sfc

# Optional environment variables:

#   PERIOD_4D          cycling time period for the analysis (default 12)
#   SKIPCYCLES         skip this many cycles when plotting from firstcycle 
#                                                to lastcycle  (default 0)
#   ECDIR              optional ecfs directory with input files (default ec:/$USER/)
#   CPDIR              optional additional directory for input (default /era/prod/$USER)
####   DEFAULT_TABLE      MARS table to use if not explicitly specified (default 128)
#   SMOOTH_NCYCLES     smoothing applied before plotting. Averages SMOOTH_NCYCLES values (default 1)
#   LIST_PARAMS_ONLY   if 1, only lists the parameters found
#   QUIET              if 1, no text output (except for the list of parameters, if requested)
#
# 20070621 D. Dee      Original code, for analysis increments only
# 2009     P. Poli     added smoothing
# 20120221 P. Poli     added 1D timeseries
# 20120222 P. Poli     Merged with dexp_tz_calc program, added zonal statistics, changed input format
# 20120404 P. Poli     Integrated into a data assimilation suite
# ---------------------------------------------------------------------------

from MetPy import *
from DiagPy import *
from MagPy import *
from ainc_dexp_ContPlot import *
import copy
from ainc_dexp_PlotUtil import attr
#sys.path.append("/home/er/erc/site-packages-needed/simplejson-2.0.7-py2.5-linux-i686.egg")
#import simplejson as json

# calling arguments
# -----------------

exp        = sys.argv[1]; expstrg=exp.replace('/','-')
expwhat    = sys.argv[2]
ctl        = sys.argv[3]; ctlstrg=ctl.replace('/','-')
ctlwhat    = sys.argv[4]
firstcycle = sys.argv[5]
lastcycle  = sys.argv[6]
parameters = sys.argv[7].rstrip().lstrip().upper().replace(' ','/').split('/')
levtypes   = sys.argv[8].rstrip().lstrip().lower().replace(' ','/').split('/')
if sys.argv[9]<>'None' and sys.argv[10]<>'None':
  levbottom  = max(int(sys.argv[9]),int(sys.argv[10])) 
  levtop     = min(int(sys.argv[9]),int(sys.argv[10])) 
else:
  levbottom  = None
  levtop     = None

# get environment variables
# -------------------------

try:
  ltext=int(os.environ['QUIET'])<>1
except:
  ltext=True

try:
  anstep = int(os.environ['PERIOD_4D'])
except:
  anstep = 12
if ltext:
  print "Analysis cycling time period is ", anstep, "hours"

try:
  skipc = int(os.environ['SKIPCYCLES'])
except:
  skipc = 0
tstep = anstep*(skipc + 1)
if ltext:
  print "Statistics read every", tstep, "hours"

try:
  ecdir = os.environ['ECDIR']
except:
  ecdir = os.environ['USER']
if not ecdir.startswith("ec:/"):
  ecdir = "ec:/" + ecdir
if ltext:
  print "Statistics copied from", ecdir

try:
  cpdir = os.environ['CPDIR']
except:
  cpdir = "/era/prod/" + os.environ['USER']
if ltext:
  print "Statistics read from", cpdir

#try:
  #default_table = os.environ['DEFAULT_TABLE']
#except:
  #default_table = "128"
#print "Default MARS table is", default_table

try:
  smooth = int(os.environ['SMOOTH_NCYCLES'])
  #smooth=14 # will only plot the average mea/std/rms over 7 days for 12-hour cycling
  #smooth=56 # will only plot the average mea/std/rms over 28 days for 12-hour cycling
  if smooth<1:
    if ltext:
      print "smooth parameter too small! smooth=1 is the minimum"
    smooth=1
except:
  smooth = 1 # no smoothing
if ltext:
  print "Statistics plotted every", tstep*smooth, "hours"
wsmooth=1./float(smooth)

try:
  llist_params_only=int(os.environ['LIST_PARAMS_ONLY'])==1
except:
  llist_params_only=False

# ---------------------------------------------------------------------------
# GRIB PARAMETERS

# modify a few scales
convert_units={
'CRWC':{'old':'[kg kg**-1]','scale':1000},
'CSWC':{'old':'[kg kg**-1]','scale':1000},
'Q':{'old':'[kg kg**-1]','scale':1000},
'CLWC':{'old':'[kg kg**-1]','scale':1000},
'CIWC':{'old':'[kg kg**-1]','scale':1000},
'O3':{'old':'[kg kg**-1]','scale':1000000},
'GO3':{'old':'[kg kg**-1]','scale':1000000},
'W':{'old':'[Pa s**-1]','scale':100},
'PV':{'old':'[K m**2 kg**-1 s**-1]','scale':100000},
'VO':{'old':'[s**-1]','scale':100000},
'D':{'old':'[s**-1]','scale':100000},
}
for kay in convert_units.keys():
	old_units=convert_units[kay]['old']
	scale    =convert_units[kay]['scale']
	if attr[kay]['units']<>old_units:
		print "unexpected unit... found ",attr[kay]['units'],' expected ',old_units
		stop
	elif scale in [100,1000,10000,100000,1000000]:
		sscale=str(scale)
		if old_units=='[kg kg**-1]':
			if scale==1000:
				new_units='[g/kg]'
			elif scale==1000000:
				new_units='[mg/kg]'
			else:
				print "unexpected scale for kg/kg... ",scale
				stop
		else:
			factor=''
			for i in range(len(sscale)):
				factor+=sscale[len(sscale)-1-i]
			new_units=old_units[:1]+factor[:1]+'.'+factor[1:]+' '+old_units[1:]
		attr[kay]['units']=new_units
		attr[kay]['scale']=scale
	else:
		if ltext:
			print "unexpected scaling factor, will be ignored...",scale

#revattr={}
for param in attr.keys():
  #if not attr[param].has_key("table"):
    #attr[param]["table"] = default_table
  if not attr[param].has_key("scale"):
    attr[param]["scale"] = 1
  #revattr[attr[param]["grb"]+'.'+attr[param]["table"]]=param

# ---------------------------------------------------------------------------
  
if exp.lower() == "era40dc":
  exp = 'ERA40'
  expwhat = 'dc'
if ctl.lower() == "era40dc":
  ctl = 'ERA40'
  ctlwhat = 'dc'

# ---------------------------------------------------------------------------

regareas = ["Global","90S-60S","60S-20S","20S-20N","20N-60N","60N-90N",
         "Oceans","Land","N_Atlantic","N_Pacific","Trop_Ocean","Sou_Oceans",
         "Europe","Africa","Asia","Australia","N_America","S_America","Arctic","Antarctica"]
#regareas = ["Global"]

# latitude bands
latareas = []; lats=[]
dlat=10
def strlat(lat):
  if abs(lat)>=10:
    llen='2'
  else:
    llen='1'
  if lat<0:
    return ("%"+llen+"iS") % abs(lat)
  else:
    return ("%"+llen+"iN") % abs(lat)
for ilat in range(180/dlat):
  lat_s=-90+ilat*dlat
  lat_n=-90+(ilat+1)*dlat
  latlabel=strlat(lat_s)+'-'+strlat(lat_n)
  latareas.append(latlabel)
  lats.append((lat_s+lat_n)/2.)

# equatorial longitude bands
equatorial_prefixes={'10S-10N-':[-10,10],'60S-10S-':[-60,-10],'10N-60N-':[10,60]}
lonareas = {}; lons={}
dlon=20
def strlon(lon):
  if abs(lon)>=100:
    llen='3'
  elif abs(lon)>=10:
    llen='2'
  else:
    llen='1'
  if lon<0:
    return ("%"+llen+"iW") % abs(lon)
  else:
    return ("%"+llen+"iE") % abs(lon)
for zone1 in equatorial_prefixes.keys():
  lonareas[zone1]=[]
  lons[zone1]=[]
  for ilon in range(360/dlon):
    lon_w=-180+ilon*dlon
    lon_e=-180+(ilon+1)*dlon
    lonlabel=zone1+strlon(lon_w)+'-'+strlon(lon_e)
    lonareas[zone1].append(lonlabel)
    lons[zone1].append((lon_w+lon_e)/2.)

# ---------------------------------------------------------------------------

def getstats(cycle,filename):

  # get the file with precomputed statistics

  target = '/'.join([cpdir,"ainc_dexp",str(cycle)[0:4],str(cycle)+filename])
  
  # -- try local disk
  if os.path.exists(target): 
    return target
  
  # -- try ecfs if not found
  ecpath = '/'.join([ecdir,"ainc_dexp",str(cycle)[0:4],str(cycle)+filename])
  try:
    ECFScopy(ecpath, target, output = None)
    if ltext:
      print "Retrieved", ecpath
    return target
  except ECFSError:
    target = None
    return target

# ---------------------------------------------------------------------------

def make_series_of_plots(descr,exp,expwhat,ctl,ctlwhat,plotname,Zmea1,Zmea2,Zavg,Zrms,xs,ys,yaxistype,levtype,levels,xtit,ldate,units,date_range):

  # 3 plots per page: mean of differences, RMS of differences, and reference field itself

  if levtype=='sfc':
    levstr="surface"
  elif levtype=='pl':
    if len(levels)>1:
      levstr="pressure levels %d-%d hPa" % (max(levels),min(levels))
    else:
      levstr="pressure level %d hPa" % (levels[0])
  elif levtype=='ml':
    if len(levels)>1:
      levstr="model levels %d-%d" % (min(levels),max(levels))
    else:
      levstr="model level %d" % (levels[0])
  else:
    print "ERROR... unknown levtype...",levtype
    exit(1)

  # title first
  txt = ' '.join(["ERA Monitoring",plotname,"for:",descr,date_range,"Fields at",levstr])
  myplot.plot_pagetitle(txt)

  txt = ' '.join(["Mean of differences",exp,expwhat,"-",ctl,ctlwhat])
  if len(ys)<>1:
    try:
      myplot.set_contours(values=Zavg,split="yes")
      myplot.plot_2d(zvalues=Zavg,xvalues=xs,yvalues=ys,yaxistype=yaxistype,xtitle=xtit,ldate=ldate,unit=units,title=[txt])
    except:
      myplot.plot_2d(zvalues=[],xvalues=xs,yvalues=ys,yaxistype=yaxistype,xtitle=xtit,ldate=ldate,unit=units,title=["Unable to plot"])
  else:
    try:
      myplot.plot_1d(yvalues=Zavg,xvalues=xs,xtitle=xtit,ldate=ldate,unit=units,title=[txt])
    except:
      myplot.plot_1d(yvalues=[],xvalues=xs,xtitle=xtit,ldate=ldate,unit=units,title=["Unable to plot"])
  
  txt = ' '.join(["Rms of differences",exp,expwhat,"-",ctl,ctlwhat])
  if len(ys)<>1:
    try:
      myplot.set_contours(values=Zrms,split="no")
      myplot.plot_2d(zvalues=Zrms,xvalues=xs,yvalues=ys,yaxistype=yaxistype,xtitle=xtit,ldate=ldate,unit=units,title=[txt])
    except:
      myplot.plot_2d(zvalues=[],xvalues=xs,yvalues=ys,yaxistype=yaxistype,xtitle=xtit,ldate=ldate,unit=units,title=["Unable to plot"])
  else:
    try:
      myplot.plot_1d(yvalues=Zrms,xvalues=xs,xtitle=xtit,ldate=ldate,unit=units,title=[txt])
    except:
      myplot.plot_1d(yvalues=[],xvalues=xs,xtitle=xtit,ldate=ldate,unit=units,title=["Unable to plot"])
  
  txt = ' '.join(["Mean",exp,expwhat])
  if len(ys)<>1:
    try:
      myplot.set_contours(values=Zmea1,split="no")
      myplot.plot_2d(zvalues=Zmea1,xvalues=xs,yvalues=ys,yaxistype=yaxistype,xtitle=xtit,ldate=ldate,unit=units,title=[txt])
    except:
      myplot.plot_2d(zvalues=[],xvalues=xs,yvalues=ys,yaxistype=yaxistype,xtitle=xtit,ldate=ldate,unit=units,title=["Unable to plot"])
  else:
    try:
      myplot.plot_1d(yvalues=[Zmea1,Zmea2],xvalues=[xs,xs],xtitle=xtit,ldate=ldate,unit=units,title=[txt,' '.join([ctl,ctlwhat])])
    except:
      myplot.plot_1d(yvalues=[],xvalues=xs,xtitle=xtit,ldate=ldate,unit=units,title=["Unable to plot"])


# -----------------------------------------
# Start plot
# ---------------------------------

myplot = ContPlot_tz()

xswap  = False  # whether we need to swap exp and ctl -- initially False, but may change as files are read

for levtype in levtypes:

  if ltext:
    print "====================================================="
    print "levtype",levtype

  if parameters==['ALL']:

    params = []     # list of parameter levels common to all cycles for which we have data

    # first loop to get list of parameters found
    for cycle in DateSequence(firstcycle,lastcycle,tstep):

      # get the file with precomputed statistics
      for xs in [xswap, not xswap]:   # try both ways if needed
        if not xs:
          filename = '_'.join(["data_tz",levtype,expstrg,expwhat,ctlstrg,ctlwhat]) + '.stats'
        else:
          filename = '_'.join(["data_tz",levtype,ctlstrg,ctlwhat,expstrg,expwhat]) + '.stats'    
        target = getstats(cycle,filename)  
        if target != None:      
          break

      if target == None:
        if ltext:
          print "No data for cycle", cycle
      else:
        xswap = xs
        if ltext:
          print "Using", target
        #print params
        statfile = open(target, mode="r") 
        # get list of parameters
        for line in statfile:
          s = line[:line.index(" ")].lower()
          if s not in params:
            params.append(s)

  else:

    #params = [attr[parameter1]['grb']+'.'+attr[parameter1]['table'] for parameter1 in parameters]
    params = [parameter1.lower() for parameter1 in parameters]

  print "params="+(' '.join(params))

  if not llist_params_only:
   # then loop again over each parameter
   for param in params:

    if ltext:
      print "now doing ",param

    #param = revattr[paramid]
    # Load time series data into memory
    # ---------------------------------
    xdiff  = False  # whether rms differences are positive at any time
    stats  = {}
    data_cycles = [] # list of cycles for which we have data
    plot_cycles = [] # list of cycles for which we plot data
    levels = []     # list of data levels common to all cycles for which we have data
    #levels= [ 150, 200, 250, 300, 400, 500, 700, 850, 925, 1000]
    #levels= [ 1, 2, 3, 5, 7, 10, 20, 30, 50, 70, 100, 150 ]
    clevls = []     # list of data levels for the current cycle

    #grb = ".".join([attr[param]["grb"],attr[param]["table"]])

    ismooth=0
    
    for cycle in DateSequence(firstcycle,lastcycle,tstep):

      # get the file with precomputed statistics

      for xs in [xswap, not xswap]:   # try both ways if needed
        if not xs:
          filename = '_'.join(["data_tz",levtype,expstrg,expwhat,ctlstrg,ctlwhat]) + '.stats'
        else:
          filename = '_'.join(["data_tz",levtype,ctlstrg,ctlwhat,expstrg,expwhat]) + '.stats'    
        target = getstats(cycle,filename)  
        if target != None:      
          break
  
      if target == None:
        
        if ltext:
          print "No data for cycle", cycle
        
      else:
  
        if cycle not in data_cycles:
          data_cycles.append(cycle)
        xswap = xs
        #print "Using", target
        statfile = open(target, mode="r") 

        # determine where we are in the smoothing
        if ismooth==0:
          save_cycle=cycle
          new_cycle=True
          #print save_cycle
        else:
          new_cycle=False
        ismooth=ismooth+1
        if ismooth==smooth:
          ismooth=0

        # read the data we want from the file
    
        clevls = []
        for line in statfile:
 
          s = string.split(line.rstrip()," ")
          #if grb.startswith(s[0]):    # Assumes default_table if not explicit in file
          if param == s[0].lower():    # Assumes default_table if not explicit in file
            if levtype<>'sfc':
              level = int(s[1])
            else:
              level = None
            if level is None or (levbottom >= level and level >= levtop):
                       
              if save_cycle not in plot_cycles:
                plot_cycles.append(save_cycle)
            
              if (levels == [] or level in levels) and level not in clevls:
                clevls.append(level)
                    
              sk = "_".join([str(save_cycle),param,s[1],s[2]])
              if new_cycle:
                stats[sk] = {}
                stats[sk]["e1av"] = 0.
                stats[sk]["e2av"] = 0.
                stats[sk]["davg"] = 0.
                stats[sk]["drms"] = 0.
              if stats.has_key(sk):
                if xswap:
                  stats[sk]["e1av"] = stats[sk]["e1av"]+float(s[4])*wsmooth
                  stats[sk]["e2av"] = stats[sk]["e2av"]+float(s[3])*wsmooth
                  stats[sk]["davg"] = stats[sk]["davg"]-float(s[5])*wsmooth
                else:
                  stats[sk]["e1av"] = stats[sk]["e1av"]+float(s[3])*wsmooth
                  stats[sk]["e2av"] = stats[sk]["e2av"]+float(s[4])*wsmooth
                  stats[sk]["davg"] = stats[sk]["davg"]+float(s[5])*wsmooth            
                stats[sk]["drms"] = stats[sk]["drms"]+float(s[7])*wsmooth
                if float(s[7])>0:
                  xdiff = True

      # we are done reading the file
      if levels == []:
        levels = clevls
        if levels != []:
          if ltext:
            print "Data levels:", levels
      elif clevls != levels:
        if ltext:
          print "Warning: data levels change on", cycle
        levels = filter(lambda lev: lev in clevls, levels)
        if ltext:
          print "Data levels:", levels
    
    # we have now read all files. Apply smoothing to leftover data, if any
    if ismooth<>0:
      sstr=str(save_cycle); nsstr=len(sstr)
      for sk in stats.keys():
        if sk[:nsstr]==sstr:
          stats[sk]["e1av"] = stats[sk]["e1av"]*float(smooth)/float(ismooth)
          stats[sk]["e2av"] = stats[sk]["e2av"]*float(smooth)/float(ismooth)
          stats[sk]["davg"] = stats[sk]["davg"]*float(smooth)/float(ismooth)
          stats[sk]["drms"] = stats[sk]["drms"]*float(smooth)/float(ismooth)

## Save data
## ---------
#stats_st= {\
#'stats':stats,'areas':areas,'levels':levels,'cycles':cycles, \
#'descr':attr[param]["descr" ], \
#'units':attr[param]["units" ], \
#'scale':attr[param]["scale" ], \
#'exp':exp,'expwhat':expwhat,'ctl':ctl,'ctlwhat':ctlwhat, \
#}
#json.dump(stats_st,open(wdir+'/stats_st.json',mode='w'))

    # Create plot for a given levtype and parameter
    # ---------------------------------------------
    if ltext:
      print "Now starting to plot ",param,levtype
    if len(plot_cycles) < smooth+1:
      if ltext:
        print "No plot: not enough cycles for plotting"
    elif plot_cycles != DateSequence(plot_cycles[0],plot_cycles[-1],tstep*smooth):
      if ltext:
        print "No plot: gap in time series"
        print "plot_cycles  :",plot_cycles
        print "sequence:",DateSequence(plot_cycles[0],plot_cycles[-1],tstep*smooth)
    elif not xdiff:
      if ltext:
        print "No plot: difference is exactly zero"
    else:
      data_cycles.sort()
      date_range=str(data_cycles[0])+'_'+str(data_cycles[-1])
      param_up = param.upper()
      descr = attr[param_up]["descr" ]
      units = attr[param_up]["units" ].replace('[','').replace(']','')
      scale = attr[param_up]["scale" ]
      
      # 1) plotting time-series
      ys=levels
      yaxistype=levtype
      plotareas=copy.copy(regareas)
      xtit='Date'
      xs=copy.copy(plot_cycles)
      ldate=True

      for area in plotareas:

        plotname='Timeseries_'+copy.copy(area)
        Zmea1 = []
        Zmea2 = []
        Zavg = []
        Zrms = []

        for lev in levels:
          
          for cycle in plot_cycles:
            
            sk = "_".join([str(cycle),param,str(lev),area])
            Zmea1.append(scale*stats[sk]["e1av"])
            Zmea2.append(scale*stats[sk]["e2av"])
            Zavg.append (scale*stats[sk]["davg"])
            Zrms.append (scale*stats[sk]["drms"])
        
        make_series_of_plots(descr,exp,expwhat,ctl,ctlwhat,plotname,Zmea1,Zmea2,Zavg,Zrms,xs,ys,yaxistype,levtype,levels,xtit,ldate,units,date_range)

      if ltext:
        print "Produced timeseries plots for", descr

      # 2) plotting cross-sections (latitude and longitude)
      ys=levels
      yaxistype=levtype
      st_plotareas={'lat':latareas}
      st_xtit={'lat':'Latitude'}
      st_xs={'lat':lats}
      st_plotname={'lat':'Latitudinal_cross-section'}
      for zone1 in equatorial_prefixes.keys():
        st_plotareas['lon'+zone1]=copy.copy(lonareas[zone1])
        st_xtit['lon'+zone1]='Longitude'
        st_xs['lon'+zone1]=copy.copy(lons[zone1])
        st_plotname['lon'+zone1]='Longitudinal_cross-section_'+zone1[:-1]
      
      for plottype in ['lat']+['lon'+zone1 for zone1 in equatorial_prefixes.keys()]:

        plotareas=st_plotareas[plottype]
        xtit=st_xtit[plottype]
        xs=st_xs[plottype]
        plotname=st_plotname[plottype]
        ldate=False

        Zmea1 = []
        Zmea2 = []
        Zavg = []
        Zrms = []

        for lev in levels:
        
          for area in plotareas:

            Zmea10=0.; Zmea20=0.; Zavg0=0.; Zrms0=0.; nq=0.

            for cycle in plot_cycles:
            
              sk = "_".join([str(cycle),param,str(lev),area])
              Zmea10+=scale*stats[sk]["e1av"]
              Zmea20+=scale*stats[sk]["e2av"]
              Zavg0 +=scale*stats[sk]["davg"]
              Zrms0 +=scale*stats[sk]["drms"]
              nq+=1.

            Zmea1.append(Zmea10/nq)
            Zmea2.append(Zmea20/nq)
            Zavg.append (Zavg0/nq)
            Zrms.append (Zrms0/nq)
        
        make_series_of_plots(descr,exp,expwhat,ctl,ctlwhat,plotname,Zmea1,Zmea2,Zavg,Zrms,xs,ys,yaxistype,levtype,levels,xtit,ldate,units,date_range)

      if ltext:
        print "Produced cross-section plots for", descr
      
      # 3) plotting time versus latitude and longitude
      st_plotareas={'lat':latareas}
      st_yaxistype_loc={'lat':'Latitude'}
      st_ys_loc={'lat':lats}
      st_plotname={'lat':'Latitude_versus_Time'}
      for zone1 in equatorial_prefixes.keys():
        st_plotareas['lon'+zone1]=copy.copy(lonareas[zone1])
        st_yaxistype_loc['lon'+zone1]='Longitude'
        st_ys_loc['lon'+zone1]=copy.copy(lons[zone1])
        st_plotname['lon'+zone1]='Longitude_versus_Time_'+zone1[:-1]
      
      for plottype in ['lat']+['lon'+zone1 for zone1 in equatorial_prefixes.keys()]:

        plotareas=st_plotareas[plottype]
        yaxistype=st_yaxistype_loc[plottype]
        ys=st_ys_loc[plottype]
        plotname=st_plotname[plottype]
        xtit='Date'
        xs=copy.copy(plot_cycles)
        ldate=True

        Zmea1 = []
        Zmea2 = []
        Zavg = []
        Zrms = []

        for area in plotareas:

          for cycle in plot_cycles:

            Zmea10=0.; Zmea20=0.; Zavg0=0.; Zrms0=0.; nq=0.

            for lev in levels:

              sk = "_".join([str(cycle),param,str(lev),area])
              Zmea10+=scale*stats[sk]["e1av"]
              Zmea20+=scale*stats[sk]["e2av"]
              Zavg0 +=scale*stats[sk]["davg"]
              Zrms0 +=scale*stats[sk]["drms"]
              nq+=1.

            Zmea1.append(Zmea10/nq)
            Zmea2.append(Zmea20/nq)
            Zavg.append (Zavg0/nq)
            Zrms.append (Zrms0/nq)
        
        make_series_of_plots(descr,exp,expwhat,ctl,ctlwhat,plotname,Zmea1,Zmea2,Zavg,Zrms,xs,ys,yaxistype,levtype,levels,xtit,ldate,units,date_range)
      
      if ltext:
        print "Produced time versus lat/lon plots for", descr
