# This MetPy script calculates mean and rms differences
# between analyses and/or forecasts
# on model levels and/or pressure levels and/or surface levels, 
# for a set of predefined regions,
# for one or more dates and times,
# for all parameters found (or a subset).
# It produces for each cycle a table containing these difference statistics 
# by level, parameter, and region.
# The resulting file(s) can be copied to ecfs and also to disc.

# Calling method:

#   ainc_dexp_calc.py exp expwhat ctl ctlwhat firstcycle lastcycle parameters levtypes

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

# Optional environment variables:

#   PERIOD_4D          cycling time period for the analysis (default 12)
#   WINDOW_OFFSET_4D   analysis offset (default 3)
#   SKIPCYCLES         skip this many cycles when looping from firstcycle 
#                                                to lastcycle  (default 0)
#   ECDIR              optional ecfs directory for output (default ec:/$USER/, if none, no copy)
#   CPDIR              optional additional directory for output (default /era/prod/$USER, if none, no copy)

# 20070621 D. Dee      Original code, for experiment differences only
# 20090721 P. Poli     Fixed land/sea bug
# 20090924 P. Poli     Fixed Field() bug
# 2010     P. Poli     Added smoothing
# 20120221 P. Poli     Added calculations for 1D surface fields and model levels
# 20120222 P. Poli     Merged with ainc_tz_calc program, added zonal statistics, changed output format
# 20120404 P. Poli     Integrated into a data assimilation suite
# 20120830 P. Poli     Added equatorial longitudes
# ---------------------------------------------------------------------------

from MetPy import *
import os
import os.path
import copy
import sys

# get calling arguments
# ---------------------

exp        = sys.argv[1]; expstrg=exp.replace('/','-')
expwhat    = sys.argv[2]
ctl        = sys.argv[3]; ctlstrg=ctl.replace('/','-')
ctlwhat    = sys.argv[4]
firstcycle = sys.argv[5]
lastcycle  = sys.argv[6]
parameters = sys.argv[7].rstrip().lstrip().upper().replace(' ','/')
levtypes   = sys.argv[8].rstrip().lstrip().lower().replace(' ','/').split('/')

# get environment variables
# -------------------------

try:
  anstep = int(os.environ['PERIOD_4D'])
except:
  anstep = 12
print "Analysis cycling time period is ", anstep, "hours"

try:
  anoffs = int(os.environ['WINDOW_OFFSET_4D'])
except:
  anoffs = 3
print "Analysis offset is", anoffs, "hours"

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
  ecdir = os.environ['USER']
if ecdir <> '':
  if not ecdir.startswith("ec:/"):
    ecdir = "ec:/" + ecdir
  print "Output will be copied to", ecdir
else:
  print "Output will not be copied to ECFS"

try:
  cpdir = os.environ['CPDIR']
except:
  cpdir = "/era/prod/" +  os.environ['USER']
if cpdir <> '':
  print "Output will be copied to disc", cpdir
else:
  print "Output will not be copied to disc"

# ---------------------------------------------------------------------------

if exp.lower() == "era40dc":
  exp = 'ERA40'
  expwhat = 'dc'
if ctl.lower() == "era40dc":
  ctl = 'ERA40'
  ctlwhat = 'dc'

def expinfo(exp,expwhat):
  exptype = expwhat[0:2]
  if len(expwhat)>2:
    expstep = int(expwhat[2:])
  else:
    expstep = 0
  if exp.lower() == "era40":
    expver = 0001
    expcls = "e4"
    expstream = "oper"
  elif exp.lower() == "era40dc": # ERA-40 daily climatology
    optargs['class']='e4'
    exptype = "em"
    expver = 0011
    expcls = "e4"
    expstream = "oper"
  elif exp.lower() == "era15":
    expver = 0001
    expcls = "er"
    expstream = "oper"
  elif exp.lower() == "oper":
    expver = 0001
    expcls = "od"
    expstream = "oper"
  elif exp.lower() == "ei":
    expver = 0001
    expcls = "ei"
    expstream = "oper"
  elif exp.isdigit(): # the following is not entirely correct
    expver = exp
    if int(exp) < 100:     # e-suites 
      expcls = "od"
    elif int(exp) < 1000:  # early era experiments 
      expcls = "e4"
    else:
      expcls = "ei"           # later era experiments
    expstream = "oper"
  elif len(exp)>6: # CLASS/EXPVER/STREAM e.g rd/fllv/enda for class=rd , expver=fllv, stream=enda
    try:
      [expcls,expver,expstream] = exp.lower().split('/')
    except:
      print "ERROR... could not interpret input argument, sorry..."
      print "Found: ",exp
      print "Expected something in the format class/expver/stream."
      exit(1)
  else:
    expver = exp
    expcls = "rd"
    expstream = "oper"
  return (expver,expcls,expstream,exptype,expstep)

(expver,expcls,expstream,exptype,expstep) = expinfo(exp,expwhat)
(ctlver,ctlcls,ctlstream,ctltype,ctlstep) = expinfo(ctl,ctlwhat)

# ---------------------------------------------------------------------------

lsmask = ["172"]                  # land-sea mask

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

areas  = ["Global","90S-60S","60S-20S","20S-20N","20N-60N","60N-90N",
          "Oceans","Land","N_Atlantic","N_Pacific","Trop_Ocean","Sou_Oceans",
          "Europe","Africa","Asia","Australia","N_America","S_America",
          "Arctic","Antarctica"]

# latitude bands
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
  areadef[latlabel] =  {"south":lat_s, "north":lat_n, "west":-180, "east": 180, "landsea":"both"}
  areas.append(latlabel)

# equatorial longitude bands
equatorial_prefixes={'10S-10N-':[-10,10],'60S-10S-':[-60,-10],'10N-60N-':[10,60]}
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
  for ilon in range(360/dlon):
    lon_w=-180+ilon*dlon
    lon_e=-180+(ilon+1)*dlon
    lonlabel=zone1+strlon(lon_w)+'-'+strlon(lon_e)
    areadef[lonlabel] =  {"south":equatorial_prefixes[zone1][0], "north":equatorial_prefixes[zone1][1], "west":lon_w, "east": lon_e, "landsea":"both"}
    areas.append(lonlabel)

# ---------------------------------------------------------------------------
  
def getfields(expver,expcls,expstream,exptype,expstep,cycle,levtype,param,target=None):

  optargs={'class':expcls}
  if target is not None:
    optargs['target']=target
  base = Date(cycle)
  date = base.format("yyyymmdd")
  time = base.time()
  if levtype<>'sfc':
    optargs['levelist']= "all"
  optargs['flags']="-n"
  f = MarsRetrieve(
    expver   = expver,
    stream   = expstream,
    type     = exptype, 
    step     = expstep,
    date     = date,
    time     = time,
    param    = param,
    levtype  = levtype,
    grid     = [1.5,1.5],
    number   = 0,
    **optargs
    )
  sys.stderr.write("Mars client succeeded and we are back in Python.\n")
  return f

# ---------------------------------------------------------------------------
     
# Get a land-sea mask (from exp, first cycle)

target = "lsmask.grb"
if os.path.exists(target):
  print "Using", target
  lsm = Field(target)
else:
  lsm = Field(getfields(expver,expcls,expstream,'an',0,(Date(firstcycle)+anoffs).format("yyyymmddhh"),'sfc','lsmask',target=target))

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

  for levtype in levtypes:

#   Create a text file for stats collection
    
    filename = '_'.join(["data_tz",levtype,expstrg,expwhat,ctlstrg,ctlwhat]) + '.stats'
    if os.path.exists(filename): os.remove(filename) 
    statfile = open(filename,mode="w")

#   Get exp fields

    expcycle = Date(cycle).verifiedDate(expstep)
    try:
      e1  = getfields(expver,expcls,expstream,exptype,expstep,expcycle,levtype,parameters)
      if levtype<>'sfc' and exptype != "dc" and parameters=="ALL":
        e1 &= getfields(expver,expcls,expstream,exptype,expstep,expcycle,levtype,"U/V")
    except:
      print "No data for", expver,expcls,expstream,exptype,expstep,expcycle,levtype,parameters
      continue
    
#   Get ctl fields

    ctlcycle = Date(cycle).verifiedDate(ctlstep)
    try:
      e2  = getfields(ctlver,ctlcls,ctlstream,ctltype,ctlstep,ctlcycle,levtype,parameters)
      if levtype<>'sfc' and ctltype != "dc" and parameters=="ALL":
        e2 &= getfields(ctlver,ctlcls,ctlstream,ctltype,ctlstep,ctlcycle,levtype,"U/V")
    except:
      print "No data for", ctlver,ctlcls,ctlstream,ctltype,ctlstep,ctlcycle,levtype,parameters
      continue
      
#   Compute statistics for common levels, parameters
    
    if levtype<>'sfc':
      e1i = FieldIndex(e1,"level","param")
      e2i = FieldIndex(e2,"level","param")
      levs1 = e1.listOf('level')
      levs2 = e2.listOf('level')
      levels = sorted([int(lev) for lev in levs1 if lev in levs2])
      print "Common levels:", levels
    else:
      e1i = FieldIndex(e1,"param")
      e2i = FieldIndex(e2,"param")
      levels = [None]
    
    pars1 = e1.listOf('param')
    pars2 = e2.listOf('param')
    params = sorted([par for par in pars1 if par in pars2])
    print "Common parameters:", params
  
    for par in params:
  
      print "  working on parameter", par, ".."
    
      for lev in levels:
       
        try: 
          optargs={}
          if lev is not None:
            optargs['level']=lev
          f1_both = e1i.constrained_access(wanted=1,simplify=True,param=par,**optargs)
          f2_both = e2i.constrained_access(wanted=1,simplify=True,param=par,**optargs)
        except:
          print "  .. no data for param, level", par, lev
          continue
        
        f1_land = f1_both + land
        f1_sea  = f1_both + sea
        f2_land = f2_both + land
        f2_sea  = f2_both + sea
          
        for area in areas:
        
          north = areadef[area]["north"]
          south = areadef[area]["south"]
          east  = areadef[area]["east" ]
          west  = areadef[area]["west" ]
        
          geo = GeoArea(north=north,south=south,east=east,west=west)
        
          landsea = areadef[area]["landsea"]
        
          if landsea == "both":
            f1 = f1_both.subField(geo)
            f2 = f2_both.subField(geo)        
            missing.clear(f1)
            missing.clear(f2)
          elif landsea == "land":
            f1 = f1_land.subField(geo)
            f2 = f2_land.subField(geo)              
            missing.apply(f1)
            missing.apply(f2)
          elif landsea == "sea":
            f1 = f1_sea.subField(geo)
            f2 = f2_sea.subField(geo)
            missing.apply(f1)
            missing.apply(f2)
          
          s = Scores(f1) 
          e1av = s.mean()
          s = Scores(f2)
          e2av = s.mean()
          s = Scores(f1,f2)
          davg = s.mean()
          dstd = s.stddev()
          drms = s.rmse()
        
          slist = [str(par),str(lev),str(area),str(e1av),str(e2av),str(davg),str(dstd),str(drms)]
              
          #slist = [str(par),str(lev),str(area),str(e1av),str(e2av),str(davg),str(drms)]
          line  = " ".join(slist) + "\n"
          statfile.write(line)
  
    statfile.close()
    
    print "Completed ", filename
    
    if ecdir <> '':
      ec_dir=ecdir+"/ainc_dexp/"+str(cycle)[0:4]
      ec_filename=ec_dir+"/"+str(cycle)+filename
      ECFScopy(filename,ec_filename,['-o'])
      print "file copied to ",ec_filename
    if cpdir <> '':
      cp_dir=cpdir+"/ainc_dexp/"+str(cycle)[0:4]
      if not os.path.exists(cp_dir):
        os.system("mkdir -p "+cp_dir)
      cp_filename=cp_dir+"/"+str(cycle)+filename
      os.system("cp -f "+filename+" "+cp_filename)
      print "file copied to",cp_filename

  # end of loop on levtype
 
print "All done."
