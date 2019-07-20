#!/bin/bash

### Emily's version of running MUSC
### Based on advice from Eoin Whelan, HIRLAM system team member

bold=$(tput bold)
normal=$(tput sgr0)
unline=$(tput smul)

usage() {

PROGNAME=`basename $0`

cat << USAGE

${bold}NAME${normal}
        ${PROGNAME} - Compile MUSC, the AHNS Single Column Model.

${bold}USAGE${normal}
        ${PROGNAME} [ -n <nproc> ] [ -s <scratch-dir> ] [ -h ]

${bold}DESCRIPTION${normal}
        Script to compile MUSC software using HIRLAM's makeup system.

${bold}OPTIONS${normal}
        -n ${unline}nproc${normal}
            Number of parallel compilation processes to run. Default value is 1.
        
        -s ${unline}scratch-dir${normal}
            Specify an "non-standard" scratch directory. The compiled code and MUSC output will be stored in this directory.
        
        -h Help! Print usage information.

USAGE
}

#DEBUG set -x
NPROC=1
MUSCWORK=DUMMY
USAGE=0


while getopts n:h option
do
  case $option in
    n)
       NPROC=$OPTARG
       ;;
    s)
       MUSCWORK=$OPTARG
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


if [ ! -f config-sh/hm_rev  ]; then
  echo "config-sh/hm_rev does not exist."
  echo "Have you run musc_setup.sh?"
  echo "Exiting ..."
  exit 1
else
  export HREF=`cat config-sh/hm_rev`
fi

if [ ! -f Env_system ]; then
  echo "Env_system does not exist."
  echo "Have you run musc_setup.sh?"
  echo "Exiting ..."
  exit 1
fi

if [ ! -f Env_submit  ]; then
  echo "Env_submit does not exist."
  echo "Have you run musc_setup.sh?"
  echo "Exiting ..."
  exit 1
fi

echo
echo " ... setting up ${bold}${CONFIG}${normal} system environment"
export EXP=`basename ${PWD}`
. Env_system
MUSCHOME=${PWD}

if [ "${MUSCWORK}" == "DUMMY" ]; then
  if [ ! -z $HM_DATA ]; then
    MUSCWORK=`echo ${HM_DATA} | sed 's/hm_home/hm_musc/'`
  else
    MUSCWORK=${PWD}/scratch
  fi
fi

echo $MUSCWORK > config-sh/hm_wrk

mkdir -p $MUSCWORK || exit 1

## The following 4 lines merge the new source changes with what's already in your reference version
mkdir -p ${MUSCWORK}/lib/src
mkdir -p ${MUSCWORK}/lib/util

echo
echo " ... copying software to ${MUSCWORK}/lib/"

if [ ! -f ${MUSCHOME}/experiment_is_locked ]; then
  ${RSYNC-rsync} -taz ${HREF}/util/ ${MUSCWORK}/lib/util/
  ${RSYNC-rsync} -taz ${HREF}/src/ ${MUSCWORK}/lib/src/
  ${RSYNC-rsync} -taz ${HREF}/ecf/ ${MUSCWORK}/lib/ecf/
  ${RSYNC-rsync} -taz ${HREF}/scr/ ${MUSCWORK}/lib/scr/
  ${RSYNC-rsync} -taz ${HREF}/nam/ ${MUSCWORK}/lib/nam/
  ${RSYNC-rsync} -taz ${HREF}/suites/ ${MUSCWORK}/lib/suites/
fi

[ -d util ] && ${RSYNC-rsync} -taz util/ ${MUSCWORK}/lib/util/
[ -d src ]  && ${RSYNC-rsync} -taz src/ ${MUSCWORK}/lib/src/
[ -d src ]  && ${RSYNC-rsync} -taz ecf/ ${MUSCWORK}/lib/ecf/
[ -d src ]  && ${RSYNC-rsync} -taz scr/ ${MUSCWORK}/lib/scr/
[ -d src ]  && ${RSYNC-rsync} -taz nam/ ${MUSCWORK}/lib/nam/
[ -d src ]  && ${RSYNC-rsync} -taz suites/ ${MUSCWORK}/lib/suites/

cd ${MUSCWORK}

echo
echo " ... compiling with ${bold}util/makeup/config.${HARMONIE_CONFIG}${normal} using ${bold}${NPROC}${normal} processes"
lib/util/makeup/build -n ${NPROC} config.${HARMONIE_CONFIG} 

echo
echo " ... MUSC compilation complete."
touch ${MUSCHOME}/experiment_is_locked

exit 0
