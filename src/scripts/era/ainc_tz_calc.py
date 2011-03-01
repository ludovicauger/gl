# This MetPy script computes tables of mean and rms analysis increments on model 
# levels, for one or more analysis cycles. Analysis increments are defined
# at the beginning of the analysis window as the difference between the 
# 4d variational analysis (type 4v) and the forecast from the previous cycle.
#
# Calling method:
#
#   ainc_tz_calc.py exp firstcycle [lastcycle]
#
# where
#
#   exp                    experiment id, e.g. eil0, 1112, 0030, ERA15, OPER 
#   firstcycle             first cycle, e.g. 1989010100   
#   lastcycle (optional)   last cycle (default firstcycle)
#
# Optional environment variables:
#
#   ECDIR              ecfs directory for output (default ec:/$USER/exp)
#   SKIPCYCLES         skip this many cycles when looping from firstcycle 
#                                                to lastcycle (default 0)
#   WINDOW_LENGTH_4D   length of the analysis window (default 12)
#   WINDOW_OFFSET_4D   analysis time relative to window (default 3)
#
# 20070621 D. Dee
# 20090721 P. Poli     Fixed land/sea bug
# ---------------------------------------------------------------------------

from MetPy import *
import os
import os.path
import copy

# get calling arguments
# ---------------------

exp        = sys.argv[1]
firstcycle = sys.argv[2]
if len(sys.argv)>3:
  lastcycle = sys.argv[3]
else:
  lastcycle = firstcycle
  
# get environment variables
# -------------------------

try:
  anstep = int(os.environ['WINDOW_LENGTH_4D'])
except:
  anstep = 12
print "Analysis window length is", anstep, "hours"
fcstep = 6
print "Forecast step is", fcstep, "hours"
  
try:
  offset = int(os.environ['WINDOW_OFFSET_4D'])
except:
  offset = 3
print "Analysis time is", offset, "hours from start of window"

try:
  skipc = int(os.environ['SKIPCYCLES'])
except:
  skipc = 0
tstep = anstep*(skipc + 1)
if firstcycle != lastcycle:
  print "Statistics computed every", tstep, "hours"
  
try:
  ecdir = os.environ['ECDIR']    
except:
  ecdir = os.environ['USER'] + "/" + exp
if not ecdir.startswith("ec:/"):
  ecdir = "ec:/" + ecdir
print "Output will be copied to", ecdir

# ---------------------------------------------------------------------------

levtype = "ml"
param3d = ["130.128","131.128","132.128","133.128","203.128","61.210","62.210","48.210","123.210","129.210","203.210"]
#param3d = ["130.128","131.128","132.128","133.128","203.128","123.210","129.210","203.210","61.210","62.210","48.210"]
param2d = ["152.128"]
params  = param3d + param2d
lsmask  = ["172.128"]                  # land-sea mask
areas   = ["Global","90S-60S","60S-20S","20S-20N","20N-60N","60N-90N",
           "Oceans","Land","N_Atlantic","N_Pacific","Trop_Ocean","Sou_Oceans",
           "Europe","Africa","Asia","Australia","N_America","S_America",
           "Arctic","Antarctica"]

# area definitions

areadef = {};
areadef["Global"    ] = {"south":-90, "north": 90, "west":-180, "east": 180, "landsea":"both"}
areadef["90S-60S"   ] = {"south":-90, "north":-60, "west":-180, "east": 180, "landsea":"both"}
areadef["60S-20S"   ] = {"south":-60, "north":-20, "west":-180, "east": 180, "landsea":"both"}
areadef["20S-20N"   ] = {"south":-20, "north": 20, "west":-180, "east": 180, "landsea":"both"}
areadef["20N-60N"   ] = {"south": 20, "north": 60, "west":-180, "east": 180, "landsea":"both"}
areadef["60N-90N"   ] = {"south": 60, "north": 90, "west":-180, "east": 180, "landsea":"both"}
areadef["Oceans"    ] = {"south":-90, "north": 90, "west":-180, "east": 180, "landsea":"sea" }
areadef["Land"      ] = {"south":-90, "north": 90, "west":-180, "east": 180, "landsea":"land"}
areadef["N_Atlantic"] = {"south": 30, "north": 70, "west": -90, "east":  30, "landsea":"sea" }
areadef["N_Pacific" ] = {"south": 30, "north": 70, "west": 120, "east": -90, "landsea":"sea" }
areadef["Trop_Ocean"] = {"south":-20, "north": 20, "west":-180, "east": 180, "landsea":"sea" }
areadef["Sou_Oceans"] = {"south":-70, "north":-30, "west":-180, "east": 180, "landsea":"sea" }
areadef["Europe"    ] = {"south": 30, "north": 70, "west": -20, "east":  60, "landsea":"land"}
areadef["Africa"    ] = {"south":-40, "north": 30, "west": -20, "east":  60, "landsea":"land"}
areadef["Asia"      ] = {"south":  0, "north": 70, "west":  60, "east":-170, "landsea":"land"}
areadef["Australia" ] = {"south":-50, "north":  0, "west": 110, "east":-170, "landsea":"land"}
areadef["N_America" ] = {"south": 10, "north": 70, "west":-170, "east": -20, "landsea":"land"}
areadef["S_America" ] = {"south":-50, "north": 10, "west": -90, "east": -20, "landsea":"land"}
areadef["Arctic"    ] = {"south": 70, "north": 90, "west":-180, "east": 180, "landsea":"both"}
areadef["Antarctica"] = {"south":-90, "north":-70, "west":-180, "east": 180, "landsea":"both"}

# ---------------------------------------------------------------------------

def expcls(exp):
  expver = exp
  if exp.lower() == "era40":
    expver = 0001
    cls = "e4"
  elif exp.lower() == "era15":
    expver = 0001
    cls = "er"
  elif exp.lower() == "oper":
    expver = 0001
    cls = "od"
  elif exp.isdigit(): # the following is not entirely correct
    if int(exp) < 100:     # e-suites 
      cls = "od"
    elif int(exp) < 1000:  # early era experiments 
      cls = "e4"
    else:
      cls = "ei"           # later era experiments
  else:
    cls = "rd"
  return (expver,cls)

# ---------------------------------------------------------------------------
  
def getfields(cycle):
    
  (expver,cls) = expcls(exp)  
  Class={'class':cls}
     
  base   = Date(cycle) - offset 
  andate = base.format("yyyymmdd")
  antime = base.time()
  an = MarsRetrieve(
    expver   = expver,
    type     = "4v",     
    date     = andate,
    time     = antime,
    step     = 0,
    param    = params,
    levtype  = "ml",
    levelist = "all",
    grid     = [1.5,1.5],
    **Class
    )
    
  base   = Date(cycle) - fcstep
  bgdate = base.format("yyyymmdd")
  bgtime = base.time()
  bgstep = fcstep - offset
  bg = MarsRetrieve(
    expver   = expver,
    type     = "fc",     
    date     = bgdate,
    time     = bgtime,
    step     = bgstep,
    param    = params,
    levtype  = "ml",
    levelist = "all",
    grid     = [1.5,1.5],
    **Class
    )
    
  return an - bg
          
# ---------------------------------------------------------------------------
     
# Get a land-sea mask (from exp, first cycle)

target = "lsmask.grb"
if os.path.exists(target):
  print "Using", target
  lsm = Field(target)
else: 
  (expver,cls) = expcls(exp)  
  Class={'class':cls}
  base   = Date(firstcycle)
  andate = base.format("yyyymmdd")
  antime = base.time()
  lsm = Field(MarsRetrieve(
    expver   = expver,
    type     = "an",     
    date     = andate,
    time     = antime,
    step     = 0,
    param    = lsmask,
    levtype  = "sfc",
    grid     = [1.5,1.5],
    target   = target,
    **Class
    ))

land = copy.deepcopy(lsm)    # set land-points to zero, sea-points to missing value
sea  = copy.deepcopy(lsm)    # set sea-points to zero, land-points to missing value
missing = MissingValue()
missingValue = missing.defaultValue()
for index in range(len(lsm)):
  if lsm[index]<=0.5: # sea
    land[index] = missingValue
    sea[index]  = 0
  else:               # land
    land[index] = 0
    sea[index]  = missingValue
 
stats = {}

# Loop over time
   
for cycle in DateSequence(firstcycle,lastcycle,tstep):
  
  print "Working on cycle", cycle, ".."

# create a new text file for stats collection
    
  filename = '_'.join(["ainc_tz",levtype,exp]) + '.stats'
  if os.path.exists(filename): os.remove(filename) 
  statfile = open(filename,mode="w")

# Get analysis increment fields

  try:
    e1 = getfields(cycle)
  except:
    print "No data for", cycle
    continue
    
# Compute statistics
  
  e1i = FieldIndex(e1,"level","marsParam") 
  lvls = sorted([int(lev) for lev in e1.listOf('level')])

  for par in params:
    
    if par in param3d:
      levels = lvls
    else:
      levels = [1]
  
    print "  working on parameter", par, ".."
    
    for lev in levels:
       
      try: 
        f_both = e1i.constrained_access(wanted=1,simplify=True,level=lev,marsParam=par)
      except:
        print "  .. no data at level", lev
        continue
        
      f_land = f_both + land
      f_sea  = f_both + sea
          
      for area in areas:
        
        north = areadef[area]["north"]
        south = areadef[area]["south"]
        east  = areadef[area]["east" ]
        west  = areadef[area]["west" ]
        
        geo = GeoArea(north=north,south=south,east=east,west=west)
        
        landsea = areadef[area]["landsea"]
        
        if landsea == "both":
          f = f_both.subField(geo)
          missing.clear(f)
        elif landsea == "land":
          f = f_land.subField(geo)
          missing.apply(f)
        elif landsea == "sea":
          f = f_sea.subField(geo)
          missing.apply(f)
          
        s = Scores(f) 
        eavg = s.mean()
        estd = s.stddev()
        erms = s.rmse()
               
        slist = [str(par),str(lev),str(area),str(eavg),str(estd),str(erms)]
        line  = " ".join(slist) + "\n"
        statfile.write(line)
  
  statfile.close()
  
  print "Completed ", filename
  
  ECFScopy(filename,ecdir+"/"+str(cycle)+"/"+filename,['-o'])
 
print "All done."
