#
# HARMONIE experiment configuration file
# 
# Please read the documentation on https://hirlam.org/trac/wiki/HarmonieSystemDocumentation first
#
# NB! All combinations may not be valid or well tested 
#
# **** Build and bin paths ****
# Definitions about Build, should fit with hm_rev
BUILD=${BUILD-yes}                     # Turn on or off the compilation and binary build ( yes|no)
case $MAKEUP in
   no)
                                              # Definitions about gmkpack, should fit with hm_rev
      BUILD_ROOTPACK=${BUILD_ROOTPACK-yes}    # Build your own ROOTPACK if it doesn't exists (yes|no)
                                              # This may take several hours!
                                              # Make sure you have write permissions in ROOTPACK directory defined in Env_system
      REVISION=37h1                           # Revision ( or cycle ) number, has to be set even for the trunk!
      BRANCH=trunk
      VERSION=01                              # Version of revision/branch to use
      OPTION=x                                # Which gmkpack/arch/SYSTEM.HOST.OPTION file to use
   ;;
   yes)
   ;;
   *)
      echo "MAKEUP not valid or not set, Please set to yes/no in Env_system"
      exit
   ;;
esac
BINDIR=${BINDIR-$HM_DATA/bin}                 # Binary directory

PROGRAM=masterodb                       # Main MODEL Program to compile gmkpack
OTHER_PROGRAMS="oi_main ekf_main pgd blend odbtools bator ioassign odbsql blendsur addsurf surfex" # Other things to compile with gmkpack
MODEL=`echo $PROGRAM | tr '[a-z]' '[A-Z]'`
                                        # Forecast model to execute

# **** Misc, defined first because it's used later ****

CNMEXP=HARM                             # Four character experiment identifier
WRK=$HM_DATA/$CYCLEDIR                  # Work directory


# **** Model geometry ****
DOMAIN=DENMARK                          # See definitions further down
VLEV=65                                 # Vertical level definition.
                                        # HIRLAM_60, MF_60,HIRLAM_40, or
                                        # BOUNDARIES = same number of levs as on boundary file.
                                        # See the other choices from scr/Vertical_levels.pl
LL=${LL-06}                             # Forecast length   [h]


# **** High level forecast options ****
DYNAMICS="nh"                           # Hydrostatic or non-hydrostatic dynamics (h|nh)
PHYSICS="arome"                         # Main model physics flag (aladin|arome|alaro|hirald)
SURFACE="surfex"                        # Surface flag (old_surface|surfex)
DFI="none"                              # Digital filter initialization (idfi|fdfi|none)
                                        # idfi : Incremental dfi
                                        # fdfi : Full dfi
                                        # none : No initialization (AROME case)

# Highlighted physics switches
MASS_FLUX_SCHEME=edkf                   # Version of EDMF scheme (edkf|edmfm)
                                        # Only applicable if PHYSICS=arome
                                        # edkf is default AROME version
                                        # edmfm is the KNMI implementation of Eddy Diffusivity Mass Flux scheme for Meso-scale


# **** Assimilation ****
ANAATMO=3DVAR                           # Atmospheric analysis (3DVAR|4DVAR|blending|none)
ANASURF=CANARI_OI_MAIN                  # Surface analysis (CANARI|CANARI_OI_MAIN|CANARI_EKF_SURFEX|none)
                                        # CANARI            : Old style CANARI
                                        # CANARI_OI_MAIN    : CANARI + SURFEX OI  ( experimental )
                                        # CANARI_EKF_SURFEX : CANARI + SURFEX EKF ( experimental )
                                        # none              : No surface assimilation
ANASURF_MODE="before"                   # When ANASURF should be done
                                        # before            : Before ANAATMO
                                        # after             : After ANAATMO
                                        # both              : Before and after ANAATMO (Only for ANAATMO=4DVAR) 
CISBA="3-L"                             # Type of ISBA scheme in SURFEX. Options: "3-L" and "2-L"
EKF_NPERT=4                             # Number of EKF perturbed offline runs 1=WG2 2=WG2+WG1 3=WG2+WG1+TG2 4=WG2+WG1+TG2+TG1
INCV="1,1,1,1"                          # Active EKF control variables
INCO="1,1,0"                            # Active EKF observation types (Element 1=T2m, element 2=RH2m and element 3=Soil moisture) 
SST=BOUNDARY                            # Which SST fields to be used in surface analysis
                                        # BOUNDARY          : SST interpolated from the boundary file. ECMWF boundaries utilize a special method.
                                        #                     HIRLAM and HARMONIE boundaries applies T0M which should be SST over sea. 

FCINT=06                                # Assimilation cycle interval [h]
OBDIR=$HM_DATA/observations             # Observation file directory
NOUTERLOOP=1                            # 4DVAR outer loops, need to be 1 at present
ILRES=2,2                               # Resolution (in parts of full) of outer loops
TSTEP4D=600,600                         # Timestep length (seconds) of outer loops TL+AD
TL_TEST=yes                             # Only active for playfile tlad_tests
AD_TEST=yes                             # Only active for playfile tlad_tests

# **** DFI setting ****
TAUS=5400                               # cut-off frequency in second 
TSPAN=5400                              # 7200s or 5400s

# **** Nesting ****
HOST_MODEL="ifs"                        # Host model (ifs|hir|ald|ala|aro)
                                        # ifs : ecmwf data
                                        # hir : hirlam data
                                        # ald : Output from aladin physics
                                        # ala : Output from alaro physics
                                        # aro : Output from arome physics

BD_METHOD=gl_only                       # How to interpolate for a NH or/and a SURFEX run (gl_only|old)
                                        # only meaningful if HOST_MODEL=hir|ifs

BDINT=3                                 # Boundary interval in hours
BDLIB=ECMWF                             # Boundary experiment, set:
                                        # ECMWF to use MARS data
                                        # RCRa  to use RCRa data from ECFS
                                        # Other HARMONIE/HIRLAM experiment

BDDIR=$HM_DATA/${BDLIB}/archive/@YYYY@/@MM@/@DD@/@HH@   # Boundary file directory,
                                                        # For more information, read in scr/Boundary_strategy.pl
INT_BDFILE=$WRK/ELSCF${CNMEXP}ALBC@NNN@                 # Interpolated boundary file name and location
INT_SINI_FILE=$WRK/SURFXINI.lfi                         # Surfex initial file name and location

BDSTRATEGY=operational     # Which boundary strategy to follow 
                           # as defined in scr/Boundary_strategy.pl
                           # 
                           # operational: for runs using ECMWF LBC
                           # same_forecast: for runs nested under HIRLAM/ALADIN)
                           # jb_ensemble, with this you should export JB_ENS_MEMBER=some_number
                           # analysis_only
                           # latest
                           # available
                           # RCR_operational

                           # NOTE for 35h1 and cool start cycle, BDSTRATEGY 
                           # needs to be set to RCR_operational/operational 

if [ "$BDSTRATEGY" = jb_ensemble -a $DTG -ge 2010010100 ]; then
   export BDCYCLE=12
elif [ "$BDSTRATEGY" = jb_ensemble ]; then
   export BDCYCLE=24
fi

# **** Paths to archive ****
ARCHIVE=$HM_DATA/archive/$YY/$MM/$DD/$HH/    # Archive
ECFSLOC=ectmp                           # Archiving site at ECMWF-ECFS: "ec" or ECFS-TMP "ectmp"
ECFSGROUP=hirald                        # Group in which to chgrp the ECMWF archive, "default" or "hirald"
EXTRARCH=$HM_DATA/archive/extract       # Archive for fld/obs-extractions


# **** Climate files **** 
CREATE_CLIMATE=${CREATE_CLIMATE-yes}    # Run climate generation (yes|no)
CLIMDIR=$HM_DATA/climate                # Climate files directory 
BDCLIM=$HM_DATA/${BDLIB}/climate        # Boundary climate files (ald2ald,ald2aro)
                                        # This should point to intermediate aladin  
                                        # climate file in case of hir2aro,ifs2aro processes.

# **** Archiving settings ****
TFLAG="h"                               # Time flag for model output. (h|min)
                                        # h   = hour based output
                                        # min = minute based output

# Writeup times of model output (space separated list).
# The content of WRITUPTIMES, SWRITUPTIMES, PWRITUPTIMES 
# and OUTINT should be: 
#   - hours   if TFLAG="h"
#   - minutes if TFLAG="min"
# Regular output interval can be switched on by setting OUTINT>0.
# Consequently, OUTINT will override the WRITUPTIMES lists!
 
# history files (space separated list)
WRITUPTIMES="00 01 02 03 04 05 06 07 08 09 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 30 36 42 48 54 60"
# surface fields (space separated list)
SWRITUPTIMES="00 01 02 03 04 05 06 07 08 09 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 30 36 42 48 54 60"

OUTINT="-1"                             # Regular output interval if > 0 .
                                        # not used if OUTINT <= 0.
[ "$ANAATMO" = 4DVAR ] && OUTINT="3"

SURFEXOUTPUT=large                      # Surfex output type (large|small|none).
                                        # large = basic surfex file
                                        # small = surface covers excluded 
                                        # none  = no surfex output written.

ARCHIVE_ECMWF=yes                       # Archive to $ECFSLOC at ECMWF (yes|no)

# **** Postprocessing ****
OPERATIONAL_POSTP=yes                   # Postprocessing directly from the listener (yes|no)
POSTP=no                                # Postprocessing by Fullpos (yes|no)
# Postprocessing times (space separated list)
PWRITUPTIMES="00 01 02 03 04 05 06 07 08 09 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 30 36 42 48 54 60"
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

# **** Obs verification ****
VERIFY=no                               # Run verification (yes|no)
OBSEXTR=none                            # Extract observations from BUFR (bufr|vobs|none)
                                        # bufr = create vobs file from BUFR files
                                        # vobs = copy pre-extracted vobs file from VOBSDIR
VOBSDIR=$EXTRARCH                       # Local directory of pre-extracted vobs files
FLDEXTR=yes                             # Extract model data for verification from model files (yes|no)
USE_STNLIST=yes                         # Use predefined station list or use what is in the BUFR files
                                        # (yes)
VERITIMES=$WRITUPTIMES                  # Verification interval in hours (01|03|06)
VER_SDATE=$DTGBEG                       # Start verification date in format ($DTGBEG|YYYYMMDDHH)

# *** Field verification ***
FLDVER=yes                              # Main switch for field verification (yes|no)
FLDVER_HOURS="06 12 18 24 30 36 42 48"  # Hours for field verification

# *** Observation monitoring ***
OBSMONITOR=yes                          # Create Observation usage maps and departures
                                        # Only active if ANAATMO != none 

# Preset some domain values
     BDNLON=0
     BDNLAT=0
 NSMAX_LINE=-1
NMSMAX_LINE=-1
LNOEXTZ=.FALSE.


case $DOMAIN in
   SWEDEN_2.5)
      TSTEP=60                                # Time step
      NLON=450                                # Number of points (x)
      NLAT=648                                # Number of points (y)
      LONC=14.0                               # Longitude of domain centre (degrees)
      LATC=62.3                               # Latitude of domain center (degrees)
      LON0=11.0                               # Reference longitude of the projection (degrees)
      LAT0=65.0                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      BDNLON=480                              # Number of points in intermediate area (x)
      BDNLAT=675                              # Number of points in intermediate area (y)
   ;;
   TEST_11)
      TSTEP=300                               # Time step
      NLON=50                                 # Number of points (x)
      NLAT=50                                 # Number of points (y)
      LONC=14.0                               # Longitude of domain centre (degrees)
      LATC=59.2                               # Latitude of domain center (degrees)
      LON0=-10.0                              # Reference longitude of the projection (degrees)
      LAT0=59.2                               # Reference latitude of the projection (degrees)
      GSIZE=11000.                            # Grid size in meters (x,y)
      BDNLON=80                               # Number of points in intermediate area (x)
      BDNLAT=80                               # Number of points in intermediate area (y)
   ;;
   TEST_11_BIG)
      TSTEP=300                               # Time step
      NLON=100                                # Number of points (x)
      NLAT=100                                # Number of points (y)
      LONC=14.0                               # Longitude of domain centre (degrees)
      LATC=59.2                               # Latitude of domain center (degrees)
      LON0=-10.0                              # Reference longitude of the projection (degrees)
      LAT0=59.2                               # Reference latitude of the projection (degrees)
      GSIZE=11000.                            # Grid size in meters (x,y)
   ;;
   TEST_8)
      TSTEP=200                               # Time step
      NLON=50                                 # Number of points (x)
      NLAT=50                                 # Number of points (y)
      LONC=14.0                               # Longitude of domain centre (degrees)
      LATC=59.2                               # Latitude of domain center (degrees)
      LON0=-10.0                              # Reference longitude of the projection (degrees)
      LAT0=59.2                               # Reference latitude of the projection (degrees)
      GSIZE=8000.                             # Grid size in meters (x,y)
      BDNLON=80                               # Number of points in intermediate area (x)
      BDNLAT=80                               # Number of points in intermediate area (y)
   ;;
    IRELAND55)
      TSTEP=120                               # Time step
      NLON=300                                # Number of points (x)
      NLAT=300                                # Number of points (y)
      LONC=-8.5                               # Longitude of domain centre (degrees)
      LATC=54.50                              # Latitude of domain center (degrees)
      GSIZE=5500.                             # Grid size in meters (x,y)
      LON0=0.0                                # Reference longitude of the projection (degrees)
      LAT0=53.5                               # Reference latitude of the projection (degrees)
      BDNLON=320                              # Number of points in intermediate area (x)
      BDNLAT=320                              # Number of points in intermediate area (y)
   ;;
   IRELAND150)
     TSTEP=360                               # Time step
     NLON=50                                 # Number of points (x)
     NLAT=50                                 # Number of points (y)
     LONC=-8.5                               # Longitude of domain centre (degrees)
     LATC=53.50                              # Latitude of domain center (degrees)
     GSIZE=15000.                            # Grid size in meters (x,y)
     LON0=0.0                                # Reference longitude of the projection (degrees)
     LAT0=53.5                               # Reference latitude of the projection (degrees)
     BDNLON=80                              # Number of points in intermediate area (x)
     BDNLAT=80                              # Number of points in intermediate area (y)
   ;;
    IRELAND25)
      TSTEP=60                                # Time step
      NLON=540                                # Number of points (x)
      NLAT=500                                # Number of points (y)
      LONC=-7.5                               # Longitude of domain centre (degrees)
      LATC=53.50                              # Latitude of domain center (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      LON0=0.0                                # Reference longitude of the projection (degrees)
      LAT0=53.5                               # Reference latitude of the projection (degrees)
      BDNLON=320                              # Number of points in intermediate area (x)
      BDNLAT=320                              # Number of points in intermediate area (y)
   ;;
   NORWAY_POLAR)
      TSTEP=300                               # Time step
      NLON=540                                # Number of points (x)
      NLAT=450                                # Number of points (y)
      LONC=-5.0                               # Longitude of domain centre (degrees)
      LATC=70.0                               # Latitude of domain center (degrees)
      LON0=0.0                                # Reference longitude of the projection (degrees)
      LAT0=90.0                               # Reference latitude of the projection (degrees)
      GSIZE=16000.0                           # Grid size in meters (x,y)
      NMSMAX_LINE=269
      NSMAX_LINE=224
   ;;
   RCR_POLAR)
     TSTEP=360                                # Time step
     NLON=648                                 # Number of points (x)
     NLAT=540                                 # Number of points (y)
     LONC=-10.0                               # Longitude of domain centre (deg
     LATC=59.5                                # Latitude of domain center (degre
     LON0=0.0                                 # Reference longitude of the proje
     LAT0=90.0                                # Reference latitude of the projec
     GSIZE=16000.0                            # Grid size in meters (x,y)
     NMSMAX_LINE=323
     NSMAX_LINE=269 
   ;;
   AROME_2.5)
      TSTEP=60                                # Time step
      NLON=800                                # Number of points (x)
      NLAT=800                                # Number of points (y)
      LONC=8.0                                # Longitude of domain centre (degrees)
      LATC=58.0                               # Latitude of domain center (degrees)
      LON0=8.0                                # Reference longitude of the projection (degrees)
      LAT0=58.0                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      NMSMAX_LINE=399
      NSMAX_LINE=399
      BDNLON=900                              # Number of points in intermediate area (x)
      BDNLAT=900                              # Number of points in intermediate area (y)
   ;;
   H2500)
     TSTEP=60                                 # Time step
      NLON=1000                               # Number of points (x)
      NLAT=750                                # Number of points (y)
      LONC=8.0                                # Longitude of domain centre (degrees)
      LATC=58.0                               # Latitude of domain center (degrees)
      LON0=8.0                                # Reference longitude of the projection (degrees)
      LAT0=58.0                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
   ;;
   TEST_2.5)
      TSTEP=60                                # Time step
      NLON=50                                 # Number of points (x)
      NLAT=50                                 # Number of points (y)
      LONC=14.0                               # Longitude of domain centre (degrees)
      LATC=59.2                               # Latitude of domain center (degrees)
      LON0=-10.0                              # Reference longitude of the projection (degrees)
      LAT0=59.2                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      BDNLON=80                               # Number of points in intermediate area (x)
      BDNLAT=80                               # Number of points in intermediate area (y)
   ;;
   SCANDINAVIA)
      TSTEP=300                               # Time step
      NLON=256                                # Number of points (x)
      NLAT=288                                # Number of points (y)
      LONC=14.0                               # Longitude of domain centre (degrees)
      LATC=59.2                               # Latitude of domain center (degrees)
      LON0=-10.0                              # Reference longitude of the projection (degrees)
      LAT0=59.2                               # Reference latitude of the projection (degrees)
      GSIZE=11000.                            # Grid size in meters (x,y)
      BDNLON=288                              # Number of points in intermediate area (x)
      BDNLAT=300                              # Number of points in intermediate area (y)
   ;;
   SCANWIDE)
     TSTEP=300                                # Time step
     NLON=324                                 # Number of points (x)
     NLAT=360                                 # Number of points (y)
     LONC=14.0                                # Longitude of domain centre (degrees)
     LATC=59.2                                # Latitude of domain center (degrees)
     LON0=-10.0                               # Reference longitude of the projection (degrees)
     LAT0=59.2                                # Reference latitude of the projection (degrees)
     GSIZE=11000.                             # Grid size in meters (x,y)
     EZONE=63                                 # Number of points over extension zone
     BDNLON=360                               # Number of points in intermediate area (x)
     BDNLAT=384                               # Number of points in intermediate area (y)
   ;;
   SCANDINAVIA_ROTM)
      TSTEP=300                               # Time step
      NLON=256                                # Number of points (x)
      NLAT=288                                # Number of points (y)
      LONC=14.0                               # Longitude of domain centre (degrees)
      LATC=59.2                               # Latitude of domain center (degrees)
      LON0=-10.0                              # Reference longitude of the projection (degrees)
      LAT0=0.0                                # Reference latitude of the projection (degrees)
      GSIZE=11000.                            # Grid size in meters (x,y)
      BDNLON=288                              # Number of points in intermediate area (x)
      BDNLAT=300                              # Number of points in intermediate area (y)
      export LLMRT=.TRUE.                     # Flag for rotated Mercator projection
   ;;
   SCANDINAVIA_5.5)
      TSTEP=120                               # Time step
      NLON=540                                # Number of points (x)
      NLAT=600                                # Number of points (y)
      LONC=14.0                               # Longitude of domain centre (degrees)
      LATC=61.0                               # Latitude of domain center (degrees)
      LON0=-10.0                              # Reference longitude of the projection (degrees)
      LAT0=60.0                               # Reference latitude of the projection (degrees)
      GSIZE=5500.                            # Grid size in meters (x,y)
   ;;
   SWEDEN_NORTH)
      TSTEP=60                                # Time step
      NLON=288                                # Number of points (x)
      NLAT=270                                # Number of points (y)
      LONC=19.0                               # Longitude of domain centre (degrees)
      LATC=66.9                               # Latitude of domain center (degrees)
      LON0=-13.0                              # Reference longitude of the projection (degrees)
      LAT0=67.0                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      BDNLON=300                              # Number of points in intermediate area (x)
      BDNLAT=288                              # Number of points in intermediate area (y)
   ;;
   SWEDEN_SOUTH)
      TSTEP=60                                # Time step
      NLON=270                                # Number of points (x)
      NLAT=288                                # Number of points (y)
      LONC=15.0                               # Longitude of domain centre (degrees)
      LATC=58.0                               # Latitude of domain center (degrees)
      LON0=15.0                               # Reference longitude of the projection (degrees)
      LAT0=58.0                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      BDNLON=288                              # Number of points in intermediate area (x)
      BDNLAT=300                              # Number of points in intermediate area (y)
   ;;
   SWEDEN_5.5)
      TSTEP=120                               # Time step
      NLON=300                                # Number of points (x)
      NLAT=450                                # Number of points (y)
      LONC=17.4                               # Longitude of domain centre (degrees)
      LATC=61.0                               # Latitude of domain center (degrees)
      LON0=-10.0                              # Reference longitude of the projection (degrees)
      LAT0=60.0                               # Reference latitude of the projection (degrees)
      GSIZE=5500.                             # Grid size in meters (x,y)
      BDNLON=320                              # Number of points in intermediate area (x)
      BDNLAT=480                              # Number of points in intermediate area (y)
   ;;
   FINLAND_SOUTH)
      TSTEP=60                                # Time step
      NLON=300                                # Number of points (x)
      NLAT=300                                # Number of points (y)
      LONC=25.0                               # Longitude of domain centre (degrees)
      LATC=60.0                               # Latitude of domain center (degrees)
      LON0=0.0                                # Reference longitude of the projection (degrees)
      LAT0=60.0                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      BDNLON=320                              # Number of points in intermediate area (x)
      BDNLAT=320                              # Number of points in intermediate area (y)
   ;;
   FINLAND)
      TSTEP=60                                # Time step
      NLON=300                                # Number of points (x)
      NLAT=600                                # Number of points (y)
      LONC=25.5                               # Longitude of domain centre (degrees)
      LATC=64.0                               # Latitude of domain center (degrees)
      LON0=13.0                               # Reference longitude of the projection (degrees)
      LAT0=64.0                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      BDNLON=320                              # Number of points in intermediate area (x)
      BDNLAT=640                              # Number of points in intermediate area (y)
   ;;
   FRANCE_7.5)
      TSTEP=180                               # Time step
      NLON=400                                # Number of points (x)
      NLAT=400                                # Number of points (y)
      LONC=2.57831                            # Longitude of domain centre (degrees)
      LATC=46.46885                           # Latitude of domain center (degrees)
      LON0=2.57831                            # Reference longitude of the projection (degrees)
      LAT0=46.46885                           # Reference latitude of the projection (degrees)
      GSIZE=7500.                             # Grid size in meters (x,y)
      BDNLON=420                              # Number of points in intermediate area (x)
      BDNLAT=420                              # Number of points in intermediate area (y)
   ;;
   FRANCE_2.5)
      TSTEP=60                                # Time step
      NLON=750                                # Number of points (x)
      NLAT=720                                # Number of points (y)
      LONC=2.0                                # Longitude of domain centre (degrees)
      LATC=45.8                               # Latitude of domain center (degrees)
      LON0=2.0                                # Reference longitude of the projection (degrees)
      LAT0=45.8                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      BDNLON=770                              # Number of points in intermediate area (x)
      BDNLAT=740                              # Number of points in intermediate area (y)
   ;;
   GLAMEPS_v0)
      TSTEP=400                               # Time step
      NLON=512                                # Number of points (x)
      NLAT=432                                # Number of points (y)
      LONC=-4.5                               # Longitude of domain centre (degrees)
      LATC=52.3                               # Latitude of domain center (degrees)
      LON0=35.0                              # Reference longitude of the projection (degrees)
      LAT0=45.0                               # Reference latitude of the projection (degrees)
      GSIZE=11000.                            # Grid size in meters (x,y)
      BDNLON=288                              # Number of points in intermediate area (x)
      BDNLAT=300                              # Number of points in intermediate area (y)
   ;;
   NORWAY)
      TSTEP=300                               # Time step
      NLON=270                                # Number of points (x)
      NLAT=405                                # Number of points (y)
      LONC=14.0                               # Longitude of domain centre
      LATC=66.2                               # Latitude of domain center
      LON0=-40.0                              # Reference longitude of the
      LAT0=66.2                               # Reference latitude of the
      GSIZE=11000. 
      NSMAX_LINE=202
      NMSMAX_LINE=134
   ;;
   NORWAY_4KM)
      TSTEP=90                                # Time step
      NLON=300                                # Number of points (x)
      NLAT=500                                # Number of points (y)
      LONC=16.40                              # Longitude of domain centre (degrees)
      LATC=64.47                              # Latitude of domain center (degrees)
      LON0=-23.                               # Reference longitude of the projection (degrees)
      LAT0=64.35                              # Reference latitude of the projection (degrees)
      GSIZE=4000.                             # Grid size in meters (x,y)
      BDNLON=320                              # Number of points in intermediate area (x)
      BDNLAT=540                              # Number of points in intermediate area (y)
   ;;
   NORWAY_5.5)
      TSTEP=120                               # Time step
      NLON=540                                # Number of points (x)
      NLAT=810                                # Number of points (y)
      LONC=13.0                               # Longitude of domain centre
      LATC=66.0                               # Latitude of domain center
      LON0=-40.0                              # Reference longitude of the
      LAT0=68.0                               # Reference latitude of the
      GSIZE=5500.                             # Grid size in meters (x,y)
      BDNLON=600                              # Number of points in intermediate area (x)
      BDNLAT=864                              # Number of points in intermediate area (y)
   ;;
   DENMARK)
      TSTEP=60                                # Time step
      NLON=384                                # Number of points (x)
      NLAT=400                                # Number of points (y)
      LONC=9.9                                # Longitude of domain centre (degrees)
      LATC=56.3                               # Latitude of domain center (degrees)
      LON0=0.0                                # Reference longitude of the projection (degrees)
      LAT0=56.3                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      BDNLON=400                              # Number of points in intermediate area (x)
      BDNLAT=432                              # Number of points in intermediate area (y)
   ;;
   GREENLAND)
      TSTEP=150                               # Time step
      NLON=576                                # Number of points (x)
      NLAT=750                                # Number of points (y)
      LONC=-40.0                              # Longitude of domain centre (degrees)
      LATC=70.0                               # Latitude of domain center (degrees)
      LON0=-40.0                              # Reference longitude of the projection (degrees)
      LAT0=70.0                               # Reference latitude of the projection (degrees)
      GSIZE=5000.                             # Grid size in meters (x,y)
   ;;
   NARSARSUAQ)
      TSTEP=20                                # Time step
      NLON=256                                # Number of points (x)
      NLAT=256                                # Number of points (y)
      EZONE=11                                # Number of points over extension zone (x,y)
      LONC=-44.3                              # Longitude of domain centre (degrees)
      LATC=60.2                               # Latitude of domain center (degrees)
      LON0=-44.3                              # Reference longitude of the projection (degrees)
      LAT0=60.2                               # Reference latitude of the projection (degrees)
      GSIZE=2000.                             # Grid size in meters (x,y)
      BDNLON=288                              # Number of points in intermediate area (x)
      BDNLAT=288                              # Number of points in intermediate area (y)
   ;;
   ICELAND)
      TSTEP=60                                # Time step
      NLON=288                                # Number of points (x)
      NLAT=288                                # Number of points (y)
      LONC=-18.0                              # Longitude of domain centre (degrees)
      LATC=64.0                               # Latitude of domain center (degrees)
      LON0=0.0                                # Reference longitude of the projection (degrees)
      LAT0=64.0                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      BDNLON=300                              # Number of points in intermediate area (x)
      BDNLAT=300                              # Number of points in intermediate area (y)
   ;;
   IBERIA)
      TSTEP=300                               # Time step
      NLON=384                                # Number of points (x)
      NLAT=400                                # Number of points (y)
      LONC=-5.0                               # Longitude of domain centre (degrees)
      LATC=40.0                               # Latitude of domain center (degrees)
      LON0=-5.0                               # Reference longitude of the projection (degrees)
      LAT0=40.0                               # Reference latitude of the projection (degrees)
      GSIZE=11000.                            # Grid size in meters (x,y)
      BDNLON=400                              # Number of points in intermediate area (x)
      BDNLAT=432                              # Number of points in intermediate area (y)
   ;;
   IBERIA_8)
      TSTEP=300                               # Time step
      NLON=486                                # Number of points (x)
      NLAT=500                                # Number of points (y)
      LONC=-5.0                               # Longitude of domain centre (degrees)
      LATC=40.0                               # Latitude of domain center (degrees)
      LON0=-5.0                               # Reference longitude of the projection (degrees)
      LAT0=40.0                               # Reference latitude of the projection (degrees)
      GSIZE=8000.                            # Grid size in meters (x,y)
      BDNLON=512                              # Number of points in intermediate area (x)
      BDNLAT=540                              # Number of points in intermediate area (y)
   ;;
   IBERIA_2.5)
      TSTEP=60                                # Time step
      NLON=576                                # Number of points (x)
      NLAT=480                                # Number of points (y)
      LONC=-2.5                               # Longitude of domain centre (degrees)
      LATC=40.0                               # Latitude of domain center (degrees)
      LON0=-2.5                               # Reference longitude of the projection (degrees)
      LAT0=40.0                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      BDNLON=600                              # Number of points in intermediatearea (x)
      BDNLAT=576                              # Number of points in intermediatearea (y)
   ;;
   LACE)
      TSTEP=400                               # Time step
      NLON=320                                # Number of points (x)
      NLAT=288                                # Number of points (y)
      LONC=17.00                              # Longitude of domain centre (degrees)
      LATC=46.2447006399999978                # Latitude of domain center (degrees)
      LON0=17.00                              # Reference longitude of the projection (degrees)
      LAT0=46.2447006399999978                # Reference latitude of the projection (degrees)
      GSIZE=9005.31309924004927               # Grid size in meters (x,y)
   ;;
   MEDITERRANEAN)
      TSTEP=60                                # Time step
      NLON=300                                # Number of points (x)
      NLAT=300                                # Number of points (y)
      LONC=0.0                                # Longitude of domain centre (degrees)
      LATC=40.0                               # Latitude of domain center (degrees)
      LON0=0.0                                # Reference longitude of the projection (degrees)
      LAT0=40.0                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      BDNLON=320                              # Number of points in intermediate area (x)
      BDNLAT=320                              # Number of points in intermediate area (y)
   ;;
   NETHERLANDS)
      TSTEP=60                                # Time step
      NLON=300                                # Number of points (x)
      NLAT=300                                # Number of points (y)
      LONC=4.9                                # Longitude of domain centre (degrees)
      LATC=51.967                             # Latitude of domain center (degrees)
      LON0=0.0                                # Reference longitude of the projection (degrees)
      LAT0=52.5                               # Reference latitude of the projection (degrees)
      GSIZE=2500.                             # Grid size in meters (x,y)
      BDNLON=320                              # Number of points in intermediate area (x)
      BDNLAT=320                              # Number of points in intermediate area (y)
   ;;
   *)
      echo " Please set a domain "
      exit
   ;;
esac

export ARCHIVE EXTRARCH BINDIR LL WRK CLIMDIR MODEL TSTEP 
export BDLIB BDDIR BDINT BDSTRATEGY BD_METHOD
export HOST_MODEL BDNLON BDNLAT TFLAG OUTINT SURFEXOUTPUT OPERATIONAL_POSTP POSTP PPTYPE MAKEGRIB TOGRIB
export NLON NLAT LONC LATC LON0 LAT0 GSIZE NDLUXG NDGUXG NMSMAX_LINE NSMAX_LINE EZONE LNOEXTZ
export ECFSLOC ECFSGROUP NLBC FCINT DOMAIN BDCLIM CISBA EKF_NPERT INCV INCO 
export VERITIMES OBSEXTR FLDEXTR USE_STNLIST VOBSDIR
export BUILD CREATE_CLIMATE VERIFY REVISION BRANCH OPTION PROGRAM OTHER_PROGRAMS BUILD_ROOTPACK VERSION
export WRITUPTIMES SWRITUPTIMES PWRITUPTIMES FLDVER_HOURS FLDVER
export ANASURF_MODE EXT_BDDIR EXT_BDFILE EXT_ACCESS

export DR_HOOK_NOT_MPI=""
export ANAATMO ANASURF VLEV VER_SDATE ARCHIVE_ECMWF FLDEXTR SST
export NOUTERLOOP ILRES TSTEP4D
export OBDIR OBSMONITOR
export DYNAMICS PHYSICS SURFACE DFI TAUS TSPAN MASS_FLUX_SCHEME
export CNMEXP
export INT_BDFILE INT_SINI_FILE
export TL_TEST AD_TEST

# Defined your testbed list here
# The definition of the different configurations can be found in scr/Harmonie_testbed.pl
export TESTBED_LIST="ALADIN_3DVAR AROME AROME_3DVAR ALARO ALARO_3DVAR ALADIN_4DVAR"
export MITRAILLETTE=no
export TESTBED_CASES=`perl -e '$_ ="'"$TESTBED_LIST"'"; split(/ /); $TMP=scalar(@_) ; print "\$TMP" ; '`
