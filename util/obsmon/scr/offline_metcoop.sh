#!/bin/bash

if [ "$#" -ne 3 -a "$#" -ne 4 ]; then
   echo "Usage: $0 DTG COOPER_HM_DATA config [MEMBER]"
   echo "Example on elvis.nsc.liu.se:"
   echo "srun $0 2018091009 /nobackup/prod1/cooper/harmonie/MEPS_prod/ /home/sm_tryas/obsmon/scr/include.ass-orig mbr000"
   echo "Remember to set BINDIR and to add the scr directory to your path"
   exit 1
else
  DTG=$1
  COOPER_HM_DATA=$2
  config=$3
  [ $# -eq 4 ] && member=$4

  bases="odbvar odb_can odb_ccma"
  #bases="odb_can"
  np=25
fi

for basedir in $bases; do

  canari=
  case $basedir in
    odbvar) base="ecma" ;; odb_can) base="ecma"; canari="-g" ;;  odb_ccma) base="ccma" ;;
  esac

  ymd=`echo $DTG | cut -c1-8` 
  hh=`echo $DTG | cut -c9-10`
  odbpath=$COOPER_HM_DATA/${ymd}_${hh}/$member/$basedir/
  obsmon_stat_all $DTG $odbpath $base -c $config -p $np $canari $archive || exit 1
  obsmon_link_stat_all $DTG $base -c $config $canari $archive || exit 1
done
