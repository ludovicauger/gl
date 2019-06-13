#!/bin/bash

bold=$(tput bold)
normal=$(tput sgr0)
unline=$(tput smul)

usage() {

PROGNAME=`basename $0`

cat << USAGE

${bold}NAME${normal}
        ${PROGNAME} - Plot MUSC ICM* ascii output. You need to firstly run musc_convertICM2ascii.sh to generate the ascii.
        Please edit the script to include a different cmap colour palette if desired. 

${bold}USAGE${normal}
        ${PROGNAME} -d <path_to_data> -p <parameter> -l <expt_length_hours> [ -h ]

${bold}DESCRIPTION${normal}
        Script to produce MUSC time-series plots. Input: MUSC ICM data that has been converted to ASCII. Requires Python.

${bold}OPTIONS${normal}

        -d ${unline}path_to_data${normal}
           Specify full PATH to MUSC OUTPUT data directory - i.e. the path to the ICM files in ascii format.

        -p ${unline}parameter${normal}
           Choose from one of the following model-level parameters: HUMI.SPECIFI LIQUID_WATER SOLID_WATER SNOW RAIN GRAUPEL TKE
           PRESS.DEPART TEMPERATURE VERTIC.DIVER WIND.U.PHYS WIND.V.PHYS

        -l ${unline}expt_length_hours${normal}

        -h Help! Print usage information.

USAGE
}

#DEBUG set -x
DATADIR=DUMMY
PARAMETER=DUMMY
EXPTLENGTH=0
USAGE=0

while getopts d:p:l:h option
do
  case $option in
    d)
       DATADIR=$OPTARG
       ;;
    l)
       EXPTLENGTH=$OPTARG
       ;;
    p)
       PARAMETER=$OPTARG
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

if [ "${EXPTLENGTH}" == 0 ]; then
  echo "Please specify ${unline}run_length${normal} using the -l option"
  echo "Exiting ..."
  exit 1
fi


if [[ "$PARAMETER" =~ ^(HUMI.SPECIFI|LIQUID_WATER|SOLID_WATER|SNOW|RAIN|GRAUPEL|TKE|PRESS.DEPART|TEMPERATURE|VERTIC.DIVER|WIND.U.PHYS|WIND.V.PHYS)$ ]]; then
    echo "$PARAMETER is in the output files."
else
    echo "$PARAMETER is not in the output files."
    echo "Exiting ..."
    exit 1
fi

rm -f ${PARAMETER}.txt temp.txt

for file in $DATADIR/OUT+???? ; do
    grep $PARAMETER $file | grep S0 >> ${PARAMETER}.txt
done

awk -F " " '{print $5}' ${PARAMETER}.txt > temp.txt
mv temp.txt ${PARAMETER}.txt

if [ ! -s ${PARAMETER}.txt ]; then
  echo "${PARAMETER} does not exist as a model level variable in the output files. Please check your parameter name"
  echo "Exiting ..."
  exit 1
fi
 
echo 
echo  " ... Plotting model-level time-series for $EXPTLENGTH hours of data"
echo 

mkdir -p plotsmodellevts
cd plotsmodellevts
mv ../${PARAMETER}.txt .
cp ../Hm_levs .

numatmfiles=`expr ${EXPTLENGTH} \* 60 + \1`

rm -f plot1dmodellevs_${PARAMETER}.py

cat >> plot1dmodellevs_${PARAMETER}.py <<EOF

import matplotlib
import matplotlib.pyplot as plt
import matplotlib.dates  as mdates
from scipy.stats import gaussian_kde
import pandas as pd
import pickle
import datetime as dt
import numpy as np
import pylab
from mpl_toolkits.basemap import Basemap,cm
from pylab import get_cmap

# Read in Harmonie Levels
HLEVS = pd.read_csv('Hm_levs',header=None)
HOURS=${EXPTLENGTH}

# Time array
TIMES=[x for x in range(0,${numatmfiles})]

yy, xx = np.meshgrid(HLEVS,TIMES)

# Read in MUSC parameter - one array to then be split into timesteps
param=np.loadtxt("${PARAMETER}.txt",unpack=True)
param=np.reshape(param,(${numatmfiles},65),order='C')

cmap2 = get_cmap("coolwarm",lut=20)
im1=plt.pcolormesh(xx,yy,param,cmap=cmap2)

plt.colorbar()
plt.xlabel('Minutes')
plt.ylabel('Height (m)')

plt.savefig('${PARAMETER}.png',format='png')

EOF
  chmod 755 plot1dmodellevs_${PARAMETER}.py
  /usr/bin/python plot1dmodellevs_${PARAMETER}.py || exit 1

exit 0
