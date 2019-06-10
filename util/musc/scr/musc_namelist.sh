#!/bin/bash

export FCINT=1
export SCHEDULER=1
export f_JBCV=1
export f_JBBAL=1
export COMPCENTRE=1
export GMTED2010_DATA_PATH=1
export PGD_DATA_PATH=1
export E923_DATA_PATH=1
export DTG=2019031500  # Arbitrary here
export H_TREE_FILE=1

export HREF=`cat config-sh/hm_rev`
export HWRK=`cat config-sh/hm_wrk`
export HM_LIB=$HWRK/lib
export PATH=$HM_LIB/scr:$PATH

NAMELIST=namelist_atm
export MAKEUP=yes

source $HM_LIB/sms/config_exp.h
export SURFEX_LSELECT=no
export DOMAIN=MUSC
perl -S $HM_LIB/scr/CheckOptions.pl 
source $HM_LIB/sms/config_updated.h
source $HM_LIB/scr/forecast_model_settings.sh

# Below are used for creating the WRITELIST and WRITESLIST list 

hh=$1 # This is EXPTLENGTH read in from the command line via "l" option

numfilesatm=`expr $hh \* 60 \+ 1`
numfilessurf=`expr $hh \* 60 `

atm=`seq -s, 0 $numfilessurf`
sfx=`seq -s, 1 $numfilessurf`


# In this case WRITELIST and WRITESLIST means output the atm and sfx ICM* files every minute up to h hours
WRITELIST="$numfilesatm,$atm"
WRITESLIST="$numfilessurf,$sfx"

N1SFXHIS=1
POSTP="none"
NPOSTS=""
LFMWRIT=.FALSE.
LFMREAD=.FALSE.
LFAPGD=.TRUE.

export LL=06 # Was needed for NRAZTSLIST but I just chose arbitrary option here
NRAZTSLIST=$( perl -S Output_freq.pl NRAZTS )

$HM_LIB/scr/Get_namelist forecast $NAMELIST

NAMELIST=namelist_sfx

$HM_LIB/scr/Get_namelist sfx_forecast $NAMELIST

sed -e "s/BDINT/$LBDINT/" \
    -e "s/LLINC/.FALSE./" \
    -e "s/WRITESLIST/$WRITESLIST/" \
    -e "s/N1SFXHIS=N1SFXHIS/N1SFXHIS=$N1SFXHIS/g" \
    -e "s/WRITELIST/$WRITELIST/" \
    -e "s/NRAZTSLIST/$NRAZTSLIST/" \
    -e "s/ZNEN1/$ZNEN1/g" \
    -e "s/ZNEN2/$ZNEN2/g" \
    -e "s/ZNEK0/$ZNEK0/g" \
    -e "s/ZNEK1/$ZNEK1/g" \
    -e "s/ZNRADFR/$ZNRADFR/g" \
    -e "s/NBPROC/1/g" \
    -e "s/NPROCX/1/g" \
    -e "s/NPROCY/1/g" \
    -e "s/NPOSTS=NPOSTS/NPOSTS=$NPOSTS/g" \
    -e "s/NFPOS=NFPOS/NFPOS=0/g" \
    -e "s/NCONF=NCONF/NCONF=001/g" \
    -e "s/CNMEXP=CNMEXP/CNMEXP=\"MUSC\"/g" \
    -e "s/CUSTOP=CUSTOP/CUSTOP=\"h$LL\"/g" \
    -e "s/UTSTEP=UTSTEP/UTSTEP=$TSTEP/g" \
    -e "s/LSLAG=LSLAG/LSLAG=.TRUE./g" \
    -e "s/LGRADSP=LGRADSP/LGRADSP=${lgradsp}/g" \
    -e "s/=LUNBC/=${lunbc}/g" \
    -e "s/ICLOUDFRACTI/-1/g" \
    -e "s/LCLOUDFRACTI/.FALSE./g" \
    -e "s/ITKE/1/g" \
    -e "s/LFORCENL=LFORCENL/LFORCENL=.FALSE./g" \
    -e "s/NSTEP_DUMP_STATE=NSTEP_DUMP_STATE/NSTEP_DUMP_STATE=-1/" \
    namelist_atm > fort.4
    mv fort.4 namelist_atm

lpertsurf=.FALSE.
sed -e "s/LPERTSURF=LPERTSURF/LPERTSURF=$lpertsurf/" \
    -e "s/LPERTFLUX=LPERTSURF/LPERTFLUX=$lpertsurf/" \
    namelist_sfx > EXSEG1.nam

mv EXSEG1.nam namelist_sfx

