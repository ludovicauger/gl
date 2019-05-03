#!/bin/ksh

#-------------------------------------------------------------------------------
# Global functions
#-------------------------------------------------------------------------------

function CheckDir
{
        typeset f=$1; shift
        if [[ ! -d ${f} ]]; then
                echo "$1 does not exist!" ; exit
        fi
}

#-------------------------------------------------------------------------------

function InitDir
{
#	$1: from
#	$2: to
	[[ -d $2 ]] && rm -Rf $2
	if [[ -d $1 ]]; then
		cp -R $1 $2
	fi
}

#-------------------------------------------------------------------------------

function RecreateDir
{
#	$1: dir

	[[ -d $1 ]] && rm -Rf $1
	mkdir -p $1 
}

#-------------------------------------------------------------------------------

function CopyObs
{
#	$1: Remote Obsoul file
#	$2: Local Obsoul file

        cp $1 ${d_BATOR}/$2
}

#-------------------------------------------------------------------------------

function CopyEcObs
{
#       $1: Remote Obsoul file
#       $2: Local Obsoul file

        ecp -o ${d_BUFR}/$1 ${d_BATOR}/$2
}

#-------------------------------------------------------------------------------

function ArchDir {
    # Return name of archive directory given date information
    if [ $# -lt 5 -o $# -gt 6 ]; then
        echo "Usage: ArchDir rootdir YYYY MM DD HH [ensmbr]"
        exit 1
    fi
    adir=$1/$2/$3/$4/$5
    if [ $# -eq 6 ]; then
        ensmbr=$6
    else
        ensmbr=${ENSMBR--1}
    fi
    if [ $ensmbr -ge 0 ]; then
        eee=$( perl -e 'printf("%03d",shift)' $ensmbr )
	adir=$adir/mbr$eee
    fi
    echo $adir/
}

#-------------------------------------------------------------------------------

function MARS_OD_resolution {

   if [ $1 -ge 2016030800 ]; then
    DLON=0.09
    DLAT=0.09
   elif [ $1 -ge 2010012606 ]; then
    DLON=0.15
    DLAT=0.15
   elif [ $1 -ge 2006020106 ]; then
    DLON=0.25
    DLAT=0.25
   else
    DLON=0.50
    DLAT=0.50
   fi

}

#-------------------------------------------------------------------------------

function set_MARS_param {

 SFCTYPE=AN
 DATABASE=marsod
 DATABASE_ML=marsod

 case $BDSTRATEGY in 
  enda)

   #
   # EDA case
   #

   if [ "$DTG" -lt 2009010100 ]; then
    if [ $1 == "upper_air" ] ; then
      EXPVER=1
      CLASS=OD
      TYPE=FC
    else
      EXPVER=EX4L
      CLASS=RD
      TYPE=PF
      STREAM=ENFO
    fi
   elif [ "$DTG" -le 2010062118 -a "$DTG" -gt 2009123000 ]; then
      EXPVER=47
      STREAM=ENDA
      CLASS=OD
      TYPE=$TYPE
   elif [ "$DTG" -le 2013111900 ]; then
      EXPVER=1
      STREAM=ENDA
      CLASS=OD
      TYPE=$TYPE
   else
      EXPVER=1
      STREAM=ELDA
      CLASS=OD
      TYPE=$TYPE
      DLON=0.18
      DLAT=0.18
   fi
   ;;

  eps_ec)

   #
   # Old style ENS case
   #
   exit 1

   # expver=frld, class="rd", STREAM=ENFO (Peride: 10.06.2012 - 28.06.2012)
   EXPVER=${MARS_EXPVER-frld}
   STREAM=ENFO
   CLASS=RD
   TYPE=CF
   [ $ENSCTRL -gt 0 ] && TYPE=PF
   SFCTYPE=$TYPE
   ;;

  eps_ec_oper)

   #
   # ENS case
   #

   EXPVER=1
   STREAM=ENFO
   CLASS=OD
   TYPE=CF
   if [ $ENSCTRL -gt 0 ] ; then
    TYPE=PF
    DATABASE_ML="fdb5 prod"
   fi
   SFCTYPE=$TYPE
   if [ "${DATE}${HH}" -ge 2016030800 ]; then
    DLON=0.18
    DLAT=0.18
   else
    DLON=0.32
    DLAT=0.32
   fi
   ;;

  era)

   #
   # ERA interim data
   #

   CLASS=EI
   EXPVER=1
   TYPE=$TYPE
   STREAM=OPER
   DLON=0.75
   DLAT=0.75
   DATABASE=marser
   DATABASE_ML=marser
   ;;

  era5)

   #
   # ERA interim data
   #

   CLASS=EA
   EXPVER=1
   TYPE=$TYPE
   STREAM=OPER
   DLON=0.30
   DLAT=0.30
   DATABASE=marser
   DATABASE_ML=marser
   ;;
  e40)

   #
   # ERA40 data
   #

   CLASS=E4
   EXPVER=1
   TYPE=$TYPE
   STREAM=OPER
   DLON=1.25
   DLAT=1.25
   ;;

  *)

   #
   # Standard HIGHRES case
   #

   CLASS=OD
   EXPVER=1
   TYPE=$TYPE

   MARS_OD_resolution ${DATE}${HH}

   #
   # Extract Boundary project data (SCDA)
   # at 06 and 18 UTC OPER else
   #

   if [ "$STREAM" == "" ] ; then
    if [ $HH -eq 06 -o $HH -eq 18 ] ; then
      STREAM=SCDA
    else
      STREAM=OPER
    fi
   fi

   ;;

  esac

}

#
#-------------------------------
#

function get_nlev {

# Set correct number of vertical levels archived in MARS
# depending on CLASS,STREAM,EXPVER

export MARS_NLEV=0

case $CLASS in

 OD)

  # Operational data
  case $STREAM in
   OPER|SCDA)
    if [ $DTG -ge 2013062506 ] ; then
     MARS_NLEV=137
    elif [ $DTG -ge 2006020206 ] ; then
     MARS_NLEV=91
    else
     MARS_NLEV=60
    fi
   ;;
   ENFO)
     MIN_MARS_LEV=13
     MARS_NLEV=91
   ;;
   ENDA|ELDA)
   # Ensemble data assimilation 
    if [ $DTG -ge 2013062506 ] ; then
     MARS_NLEV=137
    elif [ $DTG -ge 2006020206 ] ; then
     MARS_NLEV=91
    else
     MARS_NLEV=62
    fi
    ;;
   *)
    echo "Cannot handle NLEV settings for STREAM=$STREAM"
    exit 1
    ;;
  esac
 ;;

 RD)
  # Selected RD experiments, for e.g. EPS runs
  if [ $STREAM=ENFO -a $CLASS=RD  ] ; then
   case $EXPVER in
    fsht|frld)
     MARS_NLEV=62
    ;;
    *)
     MARS_NLEV=91
    ;;
   esac
  fi

 ;;

 EI|E4)
   # ERA interim / ERA40
    MARS_NLEV=60
 ;;

 EA)
   # ERA5
    MARS_NLEV=137
 ;;
 *)
  echo "Cannot handle NLEV settings for CLASS=$CLASS"
  exit 1
 ;;

esac

if [ $MARS_NLEV -eq 0 ] ; then
 echo "MARS_get_bd did not return any useful number of levels, please check your MARS request and correct"
 exit 1
fi

}
