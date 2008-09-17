#
# HARMONIE experiment configuration file
#

# **** General paths ****
BINDIR=$HM_DATA/bin                     # Binary directory
WRK=$HM_DATA/$CYCLEDIR                  # Work directory

# ROOTPACK definitions, should fit with hm_rev
BUILD_ROOTPACK=yes                      # Only active for the Install_rootpack playfile, (yes|no)
BUILD=yes                               # Turn on or off the compilation and binary build ( yes|no)
REVISION=35h0                           # Revision ( or cycle ) number, has to be set even for the trunk!
BRANCH=trunk                            # Rootpack branch
VERSION=01                              # Version of revision/branch to use
OPTION=x                                # Which gmkpack/arch/SYSTEM.HOST.OPTION file to use 

PROGRAM=aromodb                         # Main MODEL Program to compile gmkpack
OTHER_PROGRAMS="pinuts blend odbtools bator ioassign mandalay" # Other things to compile with gmkpack
MODEL=`echo $PROGRAM | tr '[a-z]' '[A-Z]'`
                                        # Forecast model to execute

# **** Paths to archive ****
ARCHIVE=$HM_DATA/archive/$YY/$MM/$DD/$HH/    # Archive
ECFSLOC=ectmp                           # Archiving site at ECMWF-ECFS: "ec" or ECFS-TMP "ectmp"
ECFSGROUP=hirald                        # Group in which to chgrp the ECMWF archive, "default" or "hirlam"
EXTRARCH=$HM_DATA/archive/extract       # Archive for fld/obs-extractions

# **** Path to boundary files ****
BDLIB=ECMWF                             # Boundary experiment, set:
                                        # ECMWF to use MARS data
                                        # RCRa  to use RCRa data from ECFS
                                        # Other HARMONIE/HIRLAM experiment

BDDIR=$HM_DATA/${BDLIB}/archive/YYYY/MM/DD/HH # Boundary file directory 
BDSTRATEGY=same_forecast                # Which boundary strategy to follow 
                                        # as defined in scr/Boundary_strategy.pl
                                        # 
                                        # same_forecast
                                        # analysis_only
                                        # latest
                                        # available

# **** Nesting settings ****
HOST_MODEL="ifs"                        # Host model (hir|ifs|ald)
TRGT_MODEL="ald"                        # Target model (ald|aro)


# **** Climate files **** 
CREATE_CLIMATE=yes                      # Run climate generation (yes|no)
CLIMDIR=$HM_DATA/climate                # Climate files directory 
BDCLIM=$HM_DATA/${BDLIB}/climate        # Boundary climate files (ald2ald,ald2aro)
                                        # This should point to intermediate aladin  
                                        # climate file in case of hir2aro,ifs2aro processes.
SPSMORO=no                              # High order spectral smoothing for orography (yes|no)

# **** Assimilation
ANAATMO=3DVAR                           # Atmospheric analysis (3DVAR|no)
ANASURF=yes                             # Surface analysis (yes|no)
OBDIR=$HM_DATA/observations             # Observation file directory


# **** General settings ****
LL=${LL-06}                             # Forecast length   [h]
FCINT=06                                # Assimilation cycle interval [h]
BDINT=3                                 # Boundary interval [h]
ARCHINT=01                              # Archive interval  [h]

TFLAG="h"                               # Time flag for model output. (h|min)
                                        # h   = hourly output
                                        # min = specified minute output
OUTINT=""                               # Output interval in minutes.
                                        # Used only if TFLAG="min".

REDUCELFI="yes"                         # Reduced size of Surfex file (yes|no).
                                        # Smaller file contains surface 
                                        # prognostic variables, but not the 
                                        # covers.

# **** Postprocessing ****
POSTP="no"                              # Postprocessing by Fullpos (yes|no)
PPTYPE=""                               # Postprocessing type, space separated list
                                        # pp = pressure levels
                                        # md = model level diagnostics
                                        # zz = height levels
                                        # sat = satellite radiances (AROME)

# **** GRIB ****
MAKEGRIB=no                             # Conversion to GRIB (yes|no)
TOGRIB="his "$PPTYPE                    # GRIB file types to be converted, space separated list
                                        # his = history (+ surfex) files
                                        # pp = pressure levels
                                        # md = model level diagnostics
                                        # zz = height levels

# **** Verification ****
VERIFY=no                               # Run verification (yes|no)
OBSEXTR=yes                             # Extract observations from BUFR (yes|no)
FLDEXTR=yes                             # Extract model data for verification from model files (yes|no)
USE_STNLIST=yes                         # Use predefined station list or use what is in the BUFR files
                                        # (yes)
VERINT=$ARCHINT                         # Verification interval in hours (01|03|06)
VER_SDATE=$DTGBEG                       # Start verification date in format ($DTGBEG|YYYYMMDDHH)


# **** Archive_ECMWF ****               
ARCHIVE_ECMWF=yes                       # Archive to $ECFSLOC at ECMWF (yes|no)

# **** Namelist options ****
FLAG="ald_h"                            # Model/NH flag for finding right namelist etc
                                        # ald_h        Hydrostatic aladin
                                        # ald_nh       NON-Hydrostatic aladin
                                        # ald_nh_sfx   NON-Hydrostatic aladin 
                                        #              + surfex (cy32t2 and higher) 
                                        # arome        Arome
                                        # alaro_h      ALARO Hydrostatic
PHFLAG=""                               # flag for physics switch
                                        # "hlm" for hirlam
                                        # "" for default or AROME

# **** Model domain ****
DOMAIN=SCANDINAVIA        
if [ "$TRGT_MODEL" != ald ]; then
   ANAATMO=no      # NO 3DVAR for ALARO/AROME yet
fi
  # Note 3DVAR is only possible with domains SCANDINAVIA, NORWAY and RCR_POLAR 

if [ "$ANAATMO" != 3DVAR ]; then
   ANASURF=no      # Bundle surface analysis with 3DVAR for now
fi

# Preset some domain values values
     BDNLON=0
     BDNLAT=0
 NSMAX_QUAD=0
 NSMAX_LINE=0
NMSMAX_QUAD=0
NMSMAX_LINE=0

VLEV=HIRLAM_60                          # Vertical level definition.
                                        # BOUNDARIES = same number of levs as on boundary file.
                                        # See the other choices from scr/Vertical_levels.pl

case $DOMAIN in
   TEST_11)
      TSTEP=300                               # Time step
      NLON=50                                 # Number of points (x)
      NLAT=50                                 # Number of points (y)
      EZONE=11                                # Number of points over extension zone (x,y)
      LONC=14.0                               # Longitude of domain centre (degrees)
      LATC=59.2                               # Latitude of domain center (degrees)
      LON0=-10.0                              # Reference longitude of the projection (degrees)
      LAT0=59.2                               # Reference latitude of the projection (degrees)
      GSIZE=11000.                            # Grid size in meters (x,y)
      SINLAT0=0.85896                         # sin(LAT0)
      ROT=0.0                                 # An anticlockwise rotation in degrees
      if ! [ $HOST_MODEL = "ald" ] && [ $TRGT_MODEL = "aro" ] ; then
        BDNLON=80                             # Number of points in intermediate area (x)
        BDNLAT=80                             # Number of points in intermediate area (y)
      fi
   ;;
    IRELAND)
      VLEV=HIRLAM_60                          # Same as per Hirlam 7.0.X
      TSTEP=60                                # Time step
      NLON=300                               # Number of points (x)
      NLAT=300                                # Number of points (y)
      EZONE=11                               # Number of points over extension zone (x,y)
      LONC=-7.5                                # Longitude of domain centre (degrees)
      LATC=53.50                               # Latitude of domain center (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      LON0=0.0                                # Reference longitude of the projection (degrees)
      LAT0=53.5                               # Reference latitude of the projection (degrees)
     SINLAT0=0.80385                        # sin(LAT0)
   ;;
   NORWAY_POLAR)
      TSTEP=300                               # Time step
      NLON=540                                # Number of points (x)
      NLAT=450                                # Number of points (y)
      EZONE=11                                # Number of points over extension zone (x,y)
      LONC=-5.0                               # Longitude of domain centre (degrees)
      LATC=70.0                               # Latitude of domain center (degrees)
      LON0=0.0                                # Reference longitude of the projection (degrees)
      LAT0=90.0                               # Reference latitude of the projection (degrees)
      GSIZE=16000.0                           # Grid size in meters (x,y)
      SINLAT0=1.0                             # sin(LAT0)
      ROT=0.0                                 # An anticlockwise rotation in degrees
      NMSMAX_QUAD=179                         # Spectral truncation
      NMSMAX_LINE=269
      NSMAX_QUAD=149
      NSMAX_LINE=224
   ;;
   RCR_POLAR)
     VLEV=HIRLAM_60
     TSTEP=300                                # Time step
     NLON=648                                 # Number of points (x)
     NLAT=540                                 # Number of points (y)
     EZONE=11                                 # Number of points over extension 
     LONC=-10.0                               # Longitude of domain centre (deg
     LATC=59.5                                # Latitude of domain center (degre
     LON0=0.0                                 # Reference longitude of the proje
     LAT0=90.0                                # Reference latitude of the projec
     GSIZE=16000.0                            # Grid size in meters (x,y)
     SINLAT0=0.0                              # sin(LAT0)
     ROT=0.0                                  # An anticlockwise rotation in de
     NMSMAX_QUAD=215                          # Spectral truncation
     NMSMAX_LINE=323
     NSMAX_QUAD=179
     NSMAX_LINE=269 
   ;;
   TEST_2.5)
      TSTEP=60                                # Time step
      NLON=50                                 # Number of points (x)
      NLAT=50                                 # Number of points (y)
      EZONE=11                                # Number of points over extension zone (x,y)
      LONC=14.0                               # Longitude of domain centre (degrees)
      LATC=59.2                               # Latitude of domain center (degrees)
      LON0=-10.0                              # Reference longitude of the projection (degrees)
      LAT0=59.2                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      SINLAT0=0.85896                         # sin(LAT0)
      ROT=0.0                                 # An anticlockwise rotation in degrees
      if ! [ $HOST_MODEL = "ald" ] && [ $TRGT_MODEL = "aro" ] ; then
        BDNLON=80                             # Number of points in intermediate area (x)
        BDNLAT=80                             # Number of points in intermediate area (y)
      fi
   ;;
   SCANDINAVIA)
      TSTEP=300                               # Time step
      NLON=256                                # Number of points (x)
      NLAT=288                                # Number of points (y)
      EZONE=11                                # Number of points over extension zone (x,y)
      LONC=14.0                               # Longitude of domain centre (degrees)
      LATC=59.2                               # Latitude of domain center (degrees)
      LON0=-10.0                              # Reference longitude of the projection (degrees)
      LAT0=59.2                               # Reference latitude of the projection (degrees)
      GSIZE=11000.                            # Grid size in meters (x,y)
      SINLAT0=0.85896                         # sin(LAT0)
      ROT=0.0                                 # An anticlockwise rotation in degrees
      if ! [ $HOST_MODEL = "ald" ] && [ $TRGT_MODEL = "aro" ] ; then
        BDNLON=288                            # Number of points in intermediate area (x)
        BDNLAT=300                            # Number of points in intermediate area (y)
      fi
   ;;
   SWEDEN_NORTH)
      TSTEP=60                                # Time step
      NLON=288                                # Number of points (x)
      NLAT=270                                # Number of points (y)
      EZONE=11                                # Number of points over extension zone (x,y)
      LONC=19.0                               # Longitude of domain centre (degrees)
      LATC=66.9                               # Latitude of domain center (degrees)
      LON0=-13.0                              # Reference longitude of the projection (degrees)
      LAT0=67.0                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      SINLAT0=0.92050                         # sin(LAT0)
      ROT=0.0                                 # An anticlockwise rotation in degrees
      if ! [ $HOST_MODEL = "ald" ] && [ $TRGT_MODEL = "aro" ] ; then
        BDNLON=300                            # Number of points in intermediate area (x)
        BDNLAT=288                            # Number of points in intermediate area (y)
      fi
   ;;
   SWEDEN_SOUTH)
      TSTEP=60                                # Time step
      NLON=270                                # Number of points (x)
      NLAT=288                                # Number of points (y)
      EZONE=11                                # Number of points over extension zone (x,y)
      LONC=15.0                               # Longitude of domain centre (degrees)
      LATC=58.0                               # Latitude of domain center (degrees)
      LON0=15.0                               # Reference longitude of the projection (degrees)
      LAT0=58.0                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      SINLAT0=0.84805                         # sin(LAT0)
      ROT=0.0                                 # An anticlockwise rotation in degrees
      if ! [ $HOST_MODEL = "ald" ] && [ $TRGT_MODEL = "aro" ] ; then
        BDNLON=288                            # Number of points in intermediate area (x)
        BDNLAT=300                            # Number of points in intermediate area (y)
      fi
   ;;
   SWEDEN_5.5)
      TSTEP=120                               # Time step
      NLON=300                                # Number of points (x)
      NLAT=450                                # Number of points (y)
      EZONE=11                                # Number of points over extension zone (x,y)
      LONC=17.4                               # Longitude of domain centre (degrees)
      LATC=61.0                               # Latitude of domain center (degrees)
      LON0=-10.0                              # Reference longitude of the projection (degrees)
      LAT0=60.0                               # Reference latitude of the projection (degrees)
      GSIZE=5500.                             # Grid size in meters (x,y)
      SINLAT0=0.86603
      ROT=0.0                                 # An anticlockwise rotation in degrees
      if ! [ $HOST_MODEL = "ald" ] && [ $TRGT_MODEL = "aro" ] ; then
        BDNLON=320                            # Number of points in intermediate area (x)
        BDNLAT=480                            # Number of points in intermediate area (y)
      fi
   ;;
   FINLAND_SOUTH)
      TSTEP=60                                # Time step
      NLON=300                                # Number of points (x)
      NLAT=300                                # Number of points (y)
      VLEV=40
      EZONE=11                                # Number of points over extension zone (x,y)
      LONC=25.0                               # Longitude of domain centre (degrees)
      LATC=60.0                               # Latitude of domain center (degrees)
      LON0=0.0                                # Reference longitude of the projection (degrees)
      LAT0=60.0                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      SINLAT0=0.86603                         # sin(LAT0)
      ROT=0.0                                 # An anticlockwise rotation in degrees
      if ! [ $HOST_MODEL = "ald" ] && [ $TRGT_MODEL = "aro" ] ; then
        BDNLON=320                            # Number of points in intermediate area (x)
        BDNLAT=320                            # Number of points in intermediate area (y)
      fi
   ;;
   FINLAND)
      TSTEP=60                                # Time step
      NLON=300                                # Number of points (x)
      NLAT=600                                # Number of points (y)
      VLEV=40
      EZONE=11                                # Number of points over extension zone (x,y)
      LONC=25.5                               # Longitude of domain centre (degrees)
      LATC=64.0                               # Latitude of domain center (degrees)
      LON0=13.0                               # Reference longitude of the projection (degrees)
      LAT0=64.0                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      SINLAT0=0.89879                         # sin(LAT0)
      ROT=0.0                                 # An anticlockwise rotation in degrees
      if ! [ $HOST_MODEL = "ald" ] && [ $TRGT_MODEL = "aro" ] ; then
        BDNLON=320                            # Number of points in intermediate area (x)
        BDNLAT=640                            # Number of points in intermediate area (y)
      fi
   ;;
   NORWAY)
      TSTEP=300                               # Time step
      NLON=270                                # Number of points (x)
      NLAT=405                                # Number of points (y)
      VLEV=ECMWF_60
      EZONE=11                                # Number of points over
      LONC=14.0                               # Longitude of domain centre
      LATC=66.2                               # Latitude of domain center
      LON0=-40.0                              # Reference longitude of the
      LAT0=66.2                               # Reference latitude of the
      GSIZE=11000. 
      SINLAT0=0.91496                         # sin(LAT0)
      ROT=0.0                                 # An anticlockwise rotation in degrees
      NSMAX_LINE=202
      NMSMAX_LINE=134
   ;;
   DENMARK)
      TSTEP=60                                # Time step
      NLON=384                                # Number of points (x)
      NLAT=400                                # Number of points (y)
      EZONE=11                                # Number of points over extension zone (x,y)
      LONC=9.9                                # Longitude of domain centre (degrees)
      LATC=56.3                               # Latitude of domain center (degrees)
      LON0=0.0                                # Reference longitude of the projection (degrees)
      LAT0=56.3                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      SINLAT0=0.83195                         # sin(LAT0)
      ROT=0.0                                 # An anticlockwise rotation in degrees
      if ! [ $HOST_MODEL = "ald" ] && [ $TRGT_MODEL = "aro" ] ; then
        BDNLON=400                            # Number of points in intermediate area (x)
        BDNLAT=432                            # Number of points in intermediate area (y)
      fi
   ;;
   ICELAND)
      TSTEP=60                                # Time step
      NLON=288                                # Number of points (x)
      NLAT=288                                # Number of points (y)
      EZONE=11                                # Number of points over extension zone (x,y)
      LONC=-18.0                              # Longitude of domain centre (degrees)
      LATC=64.0                               # Latitude of domain center (degrees)
      LON0=0.0                                # Reference longitude of the projection (degrees)
      LAT0=64.0                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      SINLAT0=0.89879                         # sin(LAT0)
      ROT=0.0                                 # An anticlockwise rotation in degrees
      if ! [ $HOST_MODEL = "ald" ] && [ $TRGT_MODEL = "aro" ] ; then
        BDNLON=300                            # Number of points in intermediate area (x)
        BDNLAT=300                            # Number of points in intermediate area (y)
      fi
   ;;
   IBERIA)
      TSTEP=300                               # Time step
      NLON=384                                # Number of points (x)
      NLAT=400                                # Number of points (y)
      EZONE=11                                # Number of points over extension zone (x,y)
      LONC=-5.0                               # Longitude of domain centre (degrees)
      LATC=40.0                               # Latitude of domain center (degrees)
      LON0=-5.0                               # Reference longitude of the projection (degrees)
      LAT0=40.0                               # Reference latitude of the projection (degrees)
      GSIZE=11000.                            # Grid size in meters (x,y)
      SINLAT0=0.64280                         # sin(LAT0)
      ROT=0.0                                 # An anticlockwise rotation in degrees
      if ! [ $HOST_MODEL = "ald" ] && [ $TRGT_MODEL = "aro" ] ; then
        BDNLON=400                            # Number of points in intermediate area (x)
        BDNLAT=432                            # Number of points in intermediate area (y)
      fi
   ;;
   MEDITERRANEAN)
      TSTEP=60                                # Time step
      NLON=300                                # Number of points (x)
      NLAT=300                                # Number of points (y)
      EZONE=11                                # Number of points over extension zone (x,y)
      LONC=0.0                                # Longitude of domain centre (degrees)
      LATC=40.0                               # Latitude of domain center (degrees)
      LON0=0.0                                # Reference longitude of the projection (degrees)
      LAT0=40.0                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      SINLAT0=0.64280                         # sin(LAT0)
      ROT=0.0
      if ! [ $HOST_MODEL = "ald" ] && [ $TRGT_MODEL = "aro" ] ; then
        BDNLON=320                            # Number of points in intermediate area (x)
        BDNLAT=320                            # Number of points in intermediate area (y)
      fi
   ;;
   *)
      echo " Please set a domain "
      exit
   ;;
esac


# Defining the truncation and C+I zone
# C+I
NDLUXG=`expr $NLON - $EZONE`
NDGUXG=`expr $NLAT - $EZONE`

# Truncation for linear grid 
# if not given by user
if [ $NMSMAX_LINE -eq 0 ] ; then
   TMPVAR=`expr $NLON - 2`
   NMSMAX_LINE=`expr ${TMPVAR} / 2 `
fi

if [ $NSMAX_LINE -eq 0 ] ; then
   TMPVAR=`expr $NLAT - 2`
   NSMAX_LINE=`expr ${TMPVAR} / 2 `
fi 

# Truncation for quadratic grid if not 
# given by user
if [ $NMSMAX_QUAD -eq 0 ] ; then
   TMPVAR=`expr $NLON - 2`
   NMSMAX_QUAD=`expr ${TMPVAR} / 3 `
fi

if [ $NSMAX_QUAD -eq 0 ] ; then
   TMPVAR=`expr $NLAT - 2`
   NSMAX_QUAD=`expr ${TMPVAR} / 3 `
fi

NLBC=`expr $LL / $BDINT `

export ARCHIVE EXTRARCH BINDIR LL WRK CLIMDIR MODEL TSTEP FLAG ARCHINT
export BDLIB BDDIR BDINT BDSTRATEGY 
export HOST_MODEL TRGT_MODEL PHFLAG BDNLON BDNLAT TFLAG OUTINT REDUCELFI POSTP PPTYPE MAKEGRIB TOGRIB
export NLON NLAT EZONE LONC LATC LON0 LAT0 GSIZE SINLAT0 ROT NDLUXG NDGUXG NMSMAX_LINE NSMAX_LINE NMSMAX_QUAD NSMAX_QUAD
export ECFSLOC ECFSGROUP NLBC FCINT DOMAIN BDCLIM
export VERINT OBSEXTR FLDEXTR USE_STNLIST
export BUILD CREATE_CLIMATE VERIFY REVISION BRANCH OPTION PROGRAM OTHER_PROGRAMS BUILD_ROOTPACK VERSION

export DR_HOOK_NOT_MPI=""
export ANAATMO ANASURF VLEV VER_SDATE ARCHIVE_ECMWF FLDEXTR
export OBDIR
