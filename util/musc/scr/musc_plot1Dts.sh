#!/bin/bash

bold=$(tput bold)
normal=$(tput sgr0)
unline=$(tput smul)

usage() {

PROGNAME=`basename $0`

cat << USAGE

${bold}NAME${normal}
        ${PROGNAME} - Plot MUSC lfa output

${bold}USAGE${normal}
        ${PROGNAME} -d <musc-data-dir> [ -h ]

${bold}DESCRIPTION${normal}
        Script to produce MUSC time-series plots. Input: MUSC lfa data. Requires DDHTOOLBOX and Python.

${bold}OPTIONS${normal}

        -d ${unline}musc-data-dir${normal}
           Specify PATH to MUSC OUTPUT data directory

        -n ${unline}lfa-name${normal}
           LFA parameter name (as listed by lfaminm)

        -L 
           List available (LFA) parameters

        -h Help! Print usage information.

USAGE
}

#DEBUG set -x
DATADIR=DUMMY
LFANAME=DUMMY
LFALIST=0
USAGE=0

while getopts d:n:Lh option
do
  case $option in
    d)
       DATADIR=$OPTARG
       ;;
    n)
       LFANAME=$OPTARG
       ;;
    L)
       LFALIST=1
       ;;
    h)
       USAGE=1
       ;;
    *)
       USAGE=1
       ;;
  esac
done

if [ ${USAGE} -eq 1 ]; then
  usage
  exit 1
fi

if [  ! -d ${DATADIR} ]; then
  echo "${DATADIR} does not exist. Please check your -d PATH"
  echo "Exiting ..."
  exit 1
fi

which lfac >/dev/null 2>&1 || { echo "Have you compiled and added DDHTOOLBOX to your PATH?" ; echo "Exiting ..."; exit 1 ; }

if [ ${LFALIST} -eq 1 ]; then
  PARAMLIST=`lfaminm ${DATADIR}/Out.000.0000.lfa  | grep "l=       1, " | cut -c 84- | grep -v INDICE`
  echo ${PARAMLIST}
  exit 0
fi


if [ "${LFANAME}" == "DUMMY" ] ; then
  PARAMLIST=`lfaminm ${DATADIR}/Out.000.0000.lfa  | grep "l=       1, " | cut -c 84- | grep -v INDICE`
else
  PARAMLIST=${LFANAME}
fi

noutputs=`ls ${DATADIR}/Out.*.*.lfa | wc -l`
timestep=`lfac ${DATADIR}/Out.000.0000.lfa TSPHY | awk '{printf "%d", $1}'`
vlevels=`lfac ${DATADIR}/Out.000.0000.lfa KLEV   | awk '{printf "%d", $1}'`

echo 
echo  " ... Plotting time-series for ${timestep} time-steps"
echo 

mkdir -p plots1Dts
cd plots1Dts

rm -f RSTATI.txt
for file in `ls ${DATADIR}/Out*lfa` ; do
  lfac $file RSTATI >> RSTATI.txt
done

for paramin in ${PARAMLIST}; do
  [ "${paramin}" == "NINDAT" ] && continue
  [ "${paramin}" == "NSSSSS" ] && continue
  [ "${paramin}" == "TSPHY"  ] && continue
  [ "${paramin}" == "KLEV"   ] && continue
  [ "${paramin}" == "KSTEP"  ] && continue
  [ "${paramin}" == "KCLPH"  ] && continue
  [ "${paramin}" == "PCLON"  ] && continue
  [ "${paramin}" == "PSLON"  ] && continue
  [ "${paramin}" == "PGEMU"  ] && continue
  [ "${paramin}" == "PGELAM" ] && continue
  [ "${paramin}" == "RSTATI" ] && continue
  echo  " ... Extracting data for ${paramin}"
  rm -f ${paramin}.txt ${paramin}.png
  for file in `ls ${DATADIR}/Out*lfa` ; do
    lfac $file $paramin >> ${paramin}.txt
  done

  param=${paramin}

  rm -f plot1d_${param}.py

cat >> plot1d_${param}.py <<EOF
#!/usr/bin/env python

import matplotlib
import matplotlib.pyplot as plt
import matplotlib.dates  as mdates
import numpy as np
import pylab
import datetime
import pandas as pd
from mpl_toolkits.basemap import Basemap,cm
from pylab import get_cmap

variable=np.loadtxt("${param}.txt",unpack=True)
seconds=np.loadtxt("RSTATI.txt",unpack=True)

minutes = np.arange(0, ${noutputs}, 1)

plt.plot((seconds/60),variable,'-',color='r',label='Default',linewidth=1)

plt.xlabel('Time [min]')
plt.ylabel('${param}')

plt.savefig('${param}.png',format='png')

EOF
  chmod 755 plot1d_${param}.py
  ./plot1d_${param}.py || exit 1

done
exit 0
