#!/bin/ksh
#
#   Job to run the land surface model driven by near-surface meteorological forcing
#
#  Author: original: G. Balsamo (ECMWF) September 2006 (GSWP2)
#           E. Dutra (IM/ECMWF) June 2008 Lake extension
#           E. Dutra (IM/ECMWF) Jun 2010 IBM porting and OpenMP
#           S. Boussetta (ECMWF) June 2011 Add CTESSEL
#           G. Balsamo and N. Wedi (ECMWF)  July 2011 SMS porting
#
#  Surface-only reforecast are obtained with the offline driver driven 
#  by near-surface meteorological forcing at 3-hourly frequency. Those may come
#  from external provider (e.g. GSWP2 project) or from re-analysis (e.g. ERA-Interim)
#  This model configuration was made possible by the externalisation of the surf library
#  done by Pedro Viterbo and Mats Hamrud in 2005, following the scientific developments 
#  of the universal coupler (Polcher et al. , Best et al., 2004)
#
#  The newly produce land surface state is replicating the state of a full-IFS model run for
#  all land surface prognostic and diagnostic variables from the screen-level height and below.
#  The prognostic variables can serve as initial condition to all ECMWF-configuration
#  so that for instance re-analysis can be re-actualized to the latest land surface scheme.
#  Spatial resolution can be enhanced due to the low computational cost.
#  This could serve also as "physical-forward-operator" for RTM model and as inexpensive
#  land-surface-only reanalysis cycling.

#
# set -e
#
# Setup for extraction
#-----------------
#  Set up default values 
# Script to perform monthly run

set -x 

if [ $ARCH == 'ibm_power6' ];then
  module load netcdf
  module load cdo
  module load nco
  BSUB="llsubmit"
  grib_loc="/fws1/lb/user/need/ERAI_SFC/GRIB/"    # location of grib forcing files
else
  use netcdf
  use cdo
  NCO_MODE=64;NCO_VERSION=4.0.7;use nco
  BSUB="qsub"
  grib_loc="/gpfs/lxab/htessel/ERAI_SFC/GRIB/"    # location of grib forcing files
fi

set -xeu

##=================================================
## 1. dates calculation
datelabel=%YMD%%FAMILY1%                            # date label to create files
DATE_BEG=`echo $INIBEGINDATE | cut -c1-8`       # initial date (start of run)

if [[ $LERA == "true" ]] ; then
  yyyymmdd=%YMD%%FAMILY1%01
  pastcycle=`newdate -D ${yyyymmdd} -27 | cut -c1-6`01
  pastcyclemm=`newdate -D ${yyyymmdd} -27 | cut -c5-6`
  pastcycleyyyy=`newdate -D ${yyyymmdd} -27 | cut -c1-4`
  futurecycle=`newdate -D ${yyyymmdd} +33 | cut -c1-6`01
  lastday=`newdate -D ${futurecycle} -1`
  ndays=$(( ${lastday} - ${yyyymmdd} +1 ))
  rundir=${DATA}/osm/outdata/%YMD%/%FAMILY1%     # output folder (permanent files)
  datadir=${DATA}/osm/inidata/%YMD%/%FAMILY1%    # output folder (permanent files)
  resdir=${DATA}/osm/outdata/${pastcycleyyyy}/${pastcyclemm} #location of restart file
  climdir=${DATA}/osm/inidata/fix                # location clim init file 

else
  yyyymmdd=`echo %YMD%%FAMILY1% | cut -c1-8`
  pastcycle=`newdate -D ${yyyymmdd} -1`
  pastcyclehh=`echo %YMD%%FAMILY1% | cut -c9-10`
  pastcycledd=`newdate -D ${yyyymmdd} -1 | cut -c1-8`
  futurecycle=`newdate -D ${yyyymmdd} +1 | cut -c1-8`
  lastday=$yyyymmdd
  ndays=1
  datadir=${DATA}/osm/inidata/%YMD%/%FAMILY1%    # output folder (permanent files)
  rundir=${DATA}/osm/outdata/%YMD%/%FAMILY1%     # output folder (permanent files)
  resdir=${DATA}/osm/outdata/${pastcycledd}/${pastcyclehh} #location of restart file
  climdir=${DATA}/osm/inidata/fix                # location clim init file 
fi
##=================================================
## 1. run setup
exp="GLOBAL_ERAI_LAND"                      # experiment
version=$LSMVER                             # land surface model version (see below)
OFREQ=${FREQ_PP_OSM}                        # output frequency in hours
ITER=1                                      # SPINUP ITER , main run if ITER == NITER
NITER=1                                     # number of iterations to run
TSTEP=${OSMTSTEP}                           # time step of OSM integration
HOFFORCING=${FCHEIGHT}                      # height at which the meteorological forcing corresponds (m)
OFREQ_SEC=$(( 3600*$OFREQ ))                # output frequency in seconds
NFRPOS=$(( $OFREQ_SEC/$TSTEP ))             # output frequency in steps 
nstepsday=$(( 86400/$TSTEP ))               # number of timesteps per day

## check and create RUNDIR
if [ -d $rundir ] ; then rm -rf $rundir ; fi
mkdir -p $rundir
## go to RUNDIR
cd $rundir

## link forcing files to RUNDIR location
ln -s -f ${datadir}/*_${datelabel}.nc .

case $version in
  TESSEL)
    LEVGEN=.FALSE.;LESSRO=.FALSE.;LESN09=.FALSE.;LEFLAKE=.FALSE.;LELAIV=.FALSE.;LECTESSEL=.TRUE.;LEAGS=.FALSE.;RLAIINT=0.;;
  CHTESSEL)
    LEVGEN=.TRUE.;LESSRO=.TRUE.;LESN09=.TRUE.;LEFLAKE=.FALSE.;LELAIV=.TRUE.;LECTESSEL=.TRUE.;LEAGS=.FALSE.;RLAIINT=0.;;
  CATESSEL)
    LEVGEN=.TRUE.;LESSRO=.TRUE.;LESN09=.TRUE.;LEFLAKE=.FALSE.;LELAIV=.TRUE.;LECTESSEL=.TRUE.;LEAGS=.TRUE.;RLAIINT=0.;;
  CI95TESSEL)
    LEVGEN=.TRUE.;LESSRO=.TRUE.;LESN09=.TRUE.;LEFLAKE=.FALSE.;LELAIV=.TRUE.;LECTESSEL=.TRUE.;LEAGS=.TRUE.;RLAIINT=0.95;;
  CITESSEL)
    LEVGEN=.TRUE.;LESSRO=.TRUE.;LESN09=.TRUE.;LEFLAKE=.FALSE.;LELAIV=.TRUE.;LECTESSEL=.TRUE.;LEAGS=.TRUE.;RLAIINT=1.0;;
  GPCPCATESSEL)
    LEVGEN=.TRUE.;LESSRO=.TRUE.;LESN09=.TRUE.;LEFLAKE=.FALSE.;LELAIV=.TRUE.;LECTESSEL=.TRUE.;LEAGS=.TRUE.;RLAIINT=0.;;
  SHTESSEL)
    LEVGEN=.TRUE.;LESSRO=.TRUE.;LESN09=.TRUE.;LEFLAKE=.FALSE.;LELAIV=.FALSE.;LECTESSEL=.TRUE.;LEAGS=.FALSE.;RLAIINT=0.;;
  FSTESSEL)
    LEVGEN=.TRUE.;LESSRO=.TRUE.;LESN09=.TRUE.;LEFLAKE=.TRUE.;LELAIV=.FALSE.;LECTESSEL=.TRUE.;LEAGS=.FALSE.;RLAIINT=0.;;
  LFSHTESSEL)
    LEVGEN=.TRUE.;LESSRO=.TRUE.;LESN09=.TRUE.;LEFLAKE=.TRUE.;LELAIV=.TRUE.;LECTESSEL=.TRUE.;LEAGS=.FALSE.;RLAIINT=0.;;
  LSHTESSEL)
    LEVGEN=.TRUE.;LESSRO=.TRUE.;LESN09=.TRUE.;LEFLAKE=.FALSE.;LELAIV=.TRUE.;LECTESSEL=.TRUE.;LEAGS=.FALSE.;RLAIINT=0.;;
  LSTESSEL)
    LEVGEN=.TRUE.;LESSRO=.TRUE.;LESN09=.FALSE.;LEFLAKE=.FALSE.;LELAIV=.TRUE.;LECTESSEL=.TRUE.;LEAGS=.FALSE.;RLAIINT=0.;;
  GPCPCHTESSEL)
     LEVGEN=.TRUE.;LESSRO=.TRUE.;LESN09=.TRUE.;LEFLAKE=.FALSE.;LELAIV=.TRUE.;LECTESSEL=.TRUE.;LEAGS=.FALSE.;RLAIINT=0.;;
  FLAKECHTESSEL)
    LEVGEN=.TRUE.;LESSRO=.TRUE.;LESN09=.TRUE.;LEFLAKE=.TRUE.;LELAIV=.TRUE.;LECTESSEL=.TRUE.;LEAGS=.FALSE.;RLAIINT=0.;;
  LAKEPLANET)
    LEVGEN=.TRUE.;LESSRO=.TRUE.;LESN09=.TRUE.;LEFLAKE=.TRUE.;LELAIV=.TRUE.;LECTESSEL=.FALSE.;LEAGS=.FALSE.;RLAIINT=0.;;
  *)
    echo "bad version! --> $version <--  exit"
  exit 1
esac



##==================================================
##  2. function to create input namelist 
function create_input_namelist {

cat > input << EOF
&NAMCT01S
  NSTART=$NSTART           ! first timestep of model 0 
  NSTOP=$NSTOP             ! last timestep of model 17520
  NFRPOS=$NFRPOS           ! frequency of post-processing events (time-steps)
  NFRRES=0                 ! frequency of writing intermediate restart files (time-steps)
  LNF=$LNF                 ! .T. = start, .F. = restart
  NCYCLE=2                 ! number of the experiment
  CNMEXP="${exp}_${version}"       ! name of the experiment
  /
  &NAMDYN1S
  TSTEP=$TSTEP             !  TSTEP   : length of the timestep in seconds
  NACCTYPE=2               ! =0  Forcing fluxes assument centered on timestamp (linear interp.)
                           ! =1  forward accumulation (starting at timestamp)
                           ! =2  backward accumulation (ending at timestamp)
  /
  &NAMDIM
  NLAT=0                   ! number of latitudes
  NLON=$NPOINTS            ! number of longitudes
  NDFORC=300               ! namelist forcing dimension
  NSLAB=0                  ! 2D, NSLAB = nr of latitude lines
  /
  &NAMRIP
  NINDAT=${DATE_BEG}       ! run initial date in the form YYYYMMDD 
  NSSSSS=0                 ! initial time in seconds (e.g. for 12h, 43200)
  /
  &NAM1S
  CFFORC='netcdf'          ! CHARACTER: IDENTIFIES THE FORCING DATA SET
  CFOUT='netcdf'           ! CHARACTER: IDENTIFIES THE OUTPUT DATA SET
  CFSURF='netcdf'          ! CHARACTER: IDENTIFIES THE SURFACE CLIMATOLOGY DATA SET 
  CFINIT='netcdf'          ! CHARACTER: IDENTIFIES THE INITIALIZATION DATA SET
  CMODID='$version'         ! CHARACTER: MODEL IDENTIFICATION
  CVERID='37R3'            ! CHARACTER: VERSION IDENTIFICATION 
  LACCUMW=.TRUE.           ! LOGICAL : WRITE OUT ACCUMULATED FLUXES (DEFAULT=TRUE)
  LRESET=.TRUE.            ! LOGICAL : RESET ACCUMULATION EVERY WRITE OUT TIME STEP
  NACCUR=1                 ! INTEGER : OUTPUT CDF ACCURACY: 1=SINGLE PREC, 2=DOUBLE PREC
  NDIMCDF=1                ! INTEGER : NR OF GRID DIMENSIONS
  LWREVA=$LPROD            ! LOGICAL:  WRITE EVA-OUTPUT? DEFAULT = TRUE
  LWRWAT=$LPROD            ! LOGICAL:  WRITE WAT-OUTPUT? DEFAULT = TRUE
  LWRSUB=$LPROD            ! LOGICAL:  WRITE SUB-OUTPUT? DEFAULT = TRUE
  LWRSUS=$LPROD            ! LOGICAL:  WRITE SUS-OUTPUT? DEFAULT = TRUE
  LWREFL=$LPROD            ! LOGICAL:  WRITE EFL-OUTPUT? DEFAULT = TRUE
  LWRCLD=$LPROD            ! LOGICAL:  WRITE CLD-OUTPUT? DEFAULT = TRUE
  LWRGG=$LPROD             ! LOGICAL:  WRITE GG-OUTPUT? DEFAULT = TRUE
  LWRCLM=$LPROD1           ! LOGICAL:  WRITE FIXED CLIMATE FIELDS? DEFAULT = TRUE 
  LWRLKE=$LPROD            ! LOGICAL:  WRITE LKE-OUTPUT? DEFAULT = TRUE
  LWRBIO=.FALSE.
  LWRCO2=$LPROD 
  LWRVEG=.FALSE.
  LWREXT=.FALSE.
  LWRTIL=.FALSE.
  LWRVTY=.FALSE.
  LSEMISS=.FALSE.          ! LOGICAL : EMISSIVITY SET TO CONSTANT VALUE REMISS
  LDBGS1=.FALSE.           ! LOGICAL : PRINT DEBUG INFO, EG FORCING DATA (DEFAULT=FALSE)
  /
  &NAMFORC
  ZPHISTA=${HOFFORCING}.   ! REFERENCE LEVEL (FOR T, Q) last model level ERAI
  ZUV=${HOFFORCING}.       ! REFERENCE LEVEL FOR WIND   last model level ERAI
  ZDTFORC=10800.           ! FORCING TIME STEP     3h forcing from ERAI 
  IFYYYY=$IFYYYY           ! REFERENCE YEAR
  IFMM=$IFMM               ! REFERENCE MONTH
  IFDD=$IFDD               ! REFERENCE DAY
  IFTIM=0                  ! REFERENCE TIME (HHMM)
  INSTFC=0                 ! NUMBER OF TIME STEPS TO BE READ (0 = ALL)
  NDIMFORC=1               ! NUMBER OF GRID DIMENSIONS in FORCING
  LOADIAB=.FALSE.          ! FLAG FOR APPLYING ADIABATIC HEIGHT CORRECTION
  CFORCV="Wind_N_${datelabel}.nc"
  CFORCU="Wind_E_${datelabel}.nc"
  CFORCT="Tair_${datelabel}.nc"
  CFORCQ="Qair_${datelabel}.nc"
  CFORCP="PSurf_${datelabel}.nc"
  CFORCRAIN="Rainf_${datelabel}.nc"
  CFORCSNOW="Snowf_${datelabel}.nc"
  CFORCSW="SWdown_${datelabel}.nc"
  CFORCLW="LWdown_${datelabel}.nc"
  /
  &NAMPHY
  LEVGEN=$LEVGEN           ! LOGICAL : TURN THE VAN GENUCHTEN HYDROLOGY ON
  LESSRO=$LESSRO           ! LOGICAL : TURN THE SUB-GRID SURFACE RUNOFF ON
  LEFLAKE=$LEFLAKE         ! LOGICAL : TURN THE FLAKE ON
  LESN09=$LESN09           ! LOGICAL : TURN THE NEW SNOW PARAMETERIZATION ON 
  LELAIV=$LELAIV           ! LOGICAL : TURN THE LAI SEASONAL ON
  LECTESSEL=$LECTESSEL     ! LOGICAL : TURN CTESSEL ON
  LEAGS=$LEAGS             ! LOGICAL : TURN AGS EVAPORATION
  RLAIINT=$RLAIINT
  /
EOF

}



if [ $yyyymmdd -eq $DATE_BEG ]; then # first month of run
  if [ $ITER -eq 1  ]; then # spin up run - get init and clim files
    ln -s $climdir/surfclim.nc surfclim
    ln -s $climdir/surfinit.nc soilinit
  else
    echo "get restarts and average them"
    cp ${resdir}/restartout.nc restartin.nc
  fi
  NSTART=0
  LNF=.TRUE.
  NSTOP=$(( $NSTART + $ndays*$nstepsday )) 
  NPOINTS=`ncdump -h soilinit | grep "x = " | awk '{print $3}' `
else
  cp ${resdir}/restartout.nc restartin.nc
  LNF=.FALSE.
  NSTART=`ncdump  -v step restartin.nc | grep "step =" | awk '{print $3}'`
  NSTOP=$(( $NSTART + $ndays*$nstepsday ))
  NPOINTS=`ncdump -h restartin.nc | grep "x = " | awk '{print $3}' `

fi

if [ $ITER -lt $NITER  ]; then LPROD=.FALSE.; else LPROD=.TRUE. ; fi # write output
LPROD1=.FALSE.; if [ $ITER -eq 1 -a $yyyymmdd -eq $DATE_BEG ]; then LPROD1=.TRUE.; fi # write output clim 
IFYYYY=`echo $yyyymmdd | cut -c1-4`
IFMM=`echo $yyyymmdd | cut -c5-6`
IFDD=`echo $yyyymmdd | cut -c7-8`

create_input_namelist

##=========================================================

ls ${datadir}/*

## osmMASTER
cp $BINS/osmMASTER .

echo "Run" $datelabel
time  $BINS/osmMASTER 1 >run.log 2>&1
cat run.log

pwd
echo "Output" $datelabel
ls -l o_*.nc

if [ -f restartin.nc ] ; then 
  echo "restartin.nc file used for archive tasks"
else
  ln -s $climdir/surfclim.nc restartin.nc
  echo "surfclim.nc file used for archive tasks"
fi

