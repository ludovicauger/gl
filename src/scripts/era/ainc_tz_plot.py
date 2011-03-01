# This script plots time series of mean and rms analysis increments, 
# for a set of predefined regions. 
# It uses the output of ainc_tz_calc.py.
#
# Calling method:
#
#   ainc_tz_plot.py exp param levtype levbottom levtop firstcycle lastcycle
#
# where
#
#   exp                experiment id, e.g. eil0, 1112, 0030, ERA15, OPER 
#   param              parameter to plot, e.g. T, U, O3 (see below for full list)
#   levtype            pl (pressure levels) or ml (model levels)                       
#   levbottom          lowest level 
#   levtop             highest level
#   firstcycle         first cycle, e.g. 1989010100   
#   lastcycle          last cycle, e.g. 1989013112
#
# Optional environment variables:
#
#   ECDIR              ecfs directory with input files (default ec:/$USER/exp)
#   WDIR               working directory (default $SCRATCH)
#   SKIPCYCLES         skip this many cycles when plotting (default 0)
#   WINDOW_LENGTH_4D   length of the analysis window (default 12)
#   DEFAULT_TABLE      default MARS table if not explicitly specified
#
# 20070621 D. Dee
# ---------------------------------------------------------------------------

from MetPy import *
from DiagPy import *
from MagPy import *
from ContPlot_tz import *

# get calling arguments
# ---------------------

exp        = sys.argv[1]
param      = sys.argv[2]
levtype    = sys.argv[3]
levbottom  = max(int(sys.argv[4]),int(sys.argv[5])) 
levtop     = min(int(sys.argv[4]),int(sys.argv[5])) 
firstcycle = sys.argv[6]
lastcycle  = sys.argv[7]

# get environment variables
# -------------------------

try:
  wdir = os.environ['WDIR']
except:
  wdir = os.environ['SCRATCH']
print "Working directory is", wdir
  
try:
  ecdir = os.environ['ECDIR']    
except:
  ecdir = os.environ['USER'] + "/" + exp
if not ecdir.startswith("ec:/"):
  ecdir = "ec:/" + ecdir
print "Statistics copied from", ecdir

try:
  anstep = int(os.environ['WINDOW_LENGTH_4D'])
except:
  anstep = 12
print "Analysis window length is", anstep, "hours"
  
try:
  skipc = int(os.environ['SKIPCYCLES'])
except:
  skipc = 0
tstep = anstep*(skipc + 1)
print "Statistics plotted every", tstep, "hours"
  
try:
  default_table = os.environ['DEFAULT_TABLE']
except:
  default_table = "128"
print "Default MARS table is", default_table
  
# ---------------------------------------------------------------------------

areas = ["Global","90S-60S","60S-20S","20S-20N","20N-60N","60N-90N",
         "Oceans","Land","N_Atlantic","N_Pacific","Trop_Ocean","Sou_Oceans",
         "Europe","Africa","Asia","Australia","N_America","S_America","Arctic","Antarctica"]

attr         = {}
attr["PV"  ] = {"grb":"60" , "descr":"potential vorticity", "units": "[0.00001 K m**2/(kg s)]", "scale":10000} 
attr["Z"   ] = {"grb":"129", "descr":"geopotential"       , "units": "[(m/s)**2]"} 
attr["T"   ] = {"grb":"130", "descr":"temperature"        , "units": "[K]"       } 
attr["U"   ] = {"grb":"131", "descr":"zonal wind"         , "units": "[m/s]"     } 
attr["V"   ] = {"grb":"132", "descr":"meridional wind"    , "units": "[m/s]"     } 
attr["Q"   ] = {"grb":"133", "descr":"specific humidity"  , "units": "[g/kg]"     ,   "scale":1000} 
attr["W"   ] = {"grb":"135", "descr":"vertical velocity"  , "units": "[0.01 Pa/s]",   "scale":100} 
attr["VO"  ] = {"grb":"138", "descr":"relative vorticity" , "units": "[0.00001/s]",   "scale":10000} 
attr["D"   ] = {"grb":"155", "descr":"divergence"         , "units": "[0.00001/s]",   "scale":10000} 
attr["R"   ] = {"grb":"157", "descr":"relative humidity"  , "units": "[%]"       } 
attr["O3"  ] = {"grb":"203", "descr":"ozone mixing ratio" , "units": "[mg/kg]"    ,   "scale":1000000} 
attr["CLWC"] = {"grb":"246", "descr":"cloud liquid water content", "units": "[g/kg]", "scale":1000} 
attr["CIWC"] = {"grb":"247", "descr":"cloud ice water content"   , "units": "[g/kg]", "scale":1000} 
attr["CC"  ] = {"grb":"248", "descr":"cloud cover"               , "units": "[0-1]"  } 
attr["CO"  ] = {"grb":"123", "table":"210", "descr":"CO mixing ratio" , "units": "[ug/kg]", "scale":1000000000}
attr["NOX" ] = {"grb":"129", "table":"210", "descr":"NOX mixing ratio", "units": "[ug/kg]", "scale":1000000000}
attr["GO3" ] = {"grb":"203", "table":"210", "descr":"GEMS ozone mixing ratio" , "units": "[mg/kg]", "scale":1000000} 
attr["CO2" ] = {"grb":"61", "table":"210", "descr":"CO2 mixing ratio" , "units": "[ppm]", "scale":28.96/44.0*1000000} 
attr["CH4" ] = {"grb":"62", "table":"210", "descr":"CH4 mixing ratio" , "units": "[ppb]", "scale":28.96/16.0*1000000000} 
attr["AERLG"] = {"grb":"48", "table":"210", "descr":"Aerosol large mode mixing ratio" , "units": "[ug/kg]", "scale":1000000000} 

# ---------------------------------------------------------------------------

if not attr[param].has_key("table"): attr[param]["table"] = default_table
if not attr[param].has_key("scale"): attr[param]["scale"] = 1

grb = ".".join([attr[param]["grb"],attr[param]["table"]])

# -----------------------------------------
def getstats(cycle,filename):

  # get the file with precomputed statistics

  target = '/'.join([wdir,exp,str(cycle),filename]) 
  
  # -- try local disk
  if os.path.exists(target): 
    return target
      
  # -- try ecfs
  ecpath = '/'.join([ecdir,str(cycle),filename])
  try:
    ECFScopy(ecpath, target, output = None)
    print "Retrieved", ecpath
    return target
  except ECFSError:
    target = None
    return target
        
# -----------------------------------------
               
# Load time series data into memory
# ---------------------------------
stats = {}
xdiff = False
cycles = []  # list of cycles for which we have data
levels = []  # list of data levels common to all cycles for which we have data
clevls = []  # list of data levels for the current cycle
for cycle in DateSequence(firstcycle,lastcycle,tstep):

  # get the file with precomputed statistics
  
  filename = '_'.join(["ainc_tz",levtype,exp]) + '.stats'
  target = getstats(cycle,filename)
  
  if target == None:
  
    print "No data for cycle", cycle
    
  else:
  
    print "Using", target
    statfile = open(target, mode="r") 

    # read the data we want from the file
    
    clevls = []
    for line in statfile:
 
      s = string.split(line.rstrip()," ")
      if grb.startswith(s[0]):    # Assumes default_table if not explicit in file
        level = int(s[1])
        if levbottom >= level and level >= levtop:
                       
          if cycle not in cycles:          
            cycles.append(cycle)
            
          if level not in clevls:
            clevls.append(level)
                    
          sk = "_".join([str(cycle),grb,s[1],s[2]])
          stats[sk] = {}
          stats[sk]["eavg"] = float(s[3])
          stats[sk]["esdv"] = float(s[4])
          stats[sk]["erms"] = float(s[5])
          if float(s[5])>0:
            xdiff = True

  if levels == []:
    levels = clevls 
    print "Data levels:", levels
  elif clevls != levels: 
    print "Warning: data levels change on", cycle
    levels = filter(lambda lev: lev in clevls, levels)
    print "Data levels:", levels
           
# Create plots
# ------------
if not xdiff:
  print "Difference is exactly zero; no plot!"
  exit(0)
if len(cycles) < 4:
  print "Not enough cycles for plotting"
  exit(0)
if cycles != DateSequence(cycles[0],cycles[-1],tstep):
  print "Gap in time series, no plot!"
  exit(0)
if len(levels) < 4:
  print "Not enough levels for plotting"
  exit(0)

myplot = ContPlot_tz()
      
descr = attr[param]["descr" ]
units = attr[param]["units" ]
scale = attr[param]["scale" ] 

for area in areas:

  Zavg = []
  Zsdv = []

  for lev in levels:
  
    for cycle in cycles:
    
      sk = "_".join([str(cycle),grb,str(lev),area])
      Zavg.append(scale*stats[sk]["eavg"])
      Zsdv.append(scale*stats[sk]["esdv"])
      
  txt = ' '.join(["Mean",descr,units,"analysis increments for experiment",exp,": ",area])      
  try:
    myplot.set_contours(values=Zavg,split="yes")
#   myplot.set_contours(values=Zavg,split="yes",mini=-6.5,maxi=6.5)
    myplot.plot(values=Zavg,dates=cycles,levtype=levtype,levels=levels,title=[txt])
  except:
    print "Unable to plot"
    myplot.plot(values=[],dates=cycles,levtype=levtype,levels=levels,title=["Unable to plot"])
  
  txt = ' '.join(["Standard deviation",descr,units,"analysis increments for experiment",exp,": ",area])            
  try:
    myplot.set_contours(values=Zsdv,split="no")
#   myplot.set_contours(values=Zsdv,split="no",mini=-0.0,maxi=5.5)
    myplot.plot(values=Zsdv,dates=cycles,levtype=levtype,levels=levels,title=[txt])
  except:
    print "Unable to plot"
    myplot.plot(values=[],dates=cycles,levtype=levtype,levels=levels,title=["Unable to plot"])

print "Produced timeseries plots for", descr
