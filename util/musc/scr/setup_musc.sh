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
        ${PROGNAME} - Set up a new MUSC experiment, the AHNS Single Column Model.

${bold}USAGE${normal}
        ${PROGNAME} -r <harmonie-release> -c <configuration> -t <test-name> [ -C ] [ -T ] [ -h ]

${bold}DESCRIPTION${normal}
        Script to set up a new MUSC experiment.

${bold}OPTIONS${normal}
        -r ${unline}harmonie-release${normal}
           PATH to your Harmonie code directory

        -c ${unline}system-configuration${normal}
           System confgiuration file. config-sh/config.<system-configuration> file must exist.
        
        -t ${unline}test-name${normal}
           Test name. Directory util/musc/test/<experiment-name> must exist, contain input files and contain namelist files.
        
        -C List available system-configurations.

        -T List available MUSC tests.

        -h Help! Print usage information.

USAGE
}

#DEBUG set -x
HREF=DUMMY         # PATH to Harmonie
CONFIG=DUMMY       # configuration relevant to your Linux system
MUSCTEST=DUMMY
LISTCONFIG=0
LISTTESTS=0
USAGE=0


while getopts r:c:t:CTh option
do
  case $option in
    r)
       HREF=$OPTARG
       ;;
    c)
       CONFIG=$OPTARG
       ;;
    t)
       MUSCTEST=$OPTARG
       ;;
    T)
       LISTTESTS=1
       ;;
    C)
       LISTCONFIG=1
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

if [ ${HREF} == "DUMMY" ]; then
  usage
  exit 1
fi

if [ ${LISTCONFIG} -eq 1 ]; then
  echo "List of valid system-configuration names:"
  ls ${HREF}/config-sh/config.* | awk -F"/" '{print $NF}' | sed 's/config./    /g'
  exit 0
fi

if [ ${CONFIG} == "DUMMY" ]; then
  usage
  exit 1
fi

if [ ! -f ${HREF}/sms/config_exp.h ]; then
  echo "${HREF}/sms/config_exp.h does not exist."
  echo "Please run this script in the Harmonie top-level directory."
  echo "Exiting ..."
  exit 1
fi

if [ ! -f ${HREF}/config-sh/config.${CONFIG}  ]; then
  echo "${HREF}/config-sh/config.${CONFIG} does not exist."
  echo "Exiting ..."
  exit 1
fi

if [ ${LISTTESTS} -eq 1 ]; then
  echo "List of available MUSC tests:"
  ls -1d ${HREF}/util/musc/test/* | awk -F"/" '{print $NF}' | sed 's/^/    /g'
  exit 1
fi

if [ ${MUSCTEST} == "DUMMY" ]; then
  usage
  exit 1
fi

if [ ! -d ${HREF}/util/musc/test/${MUSCTEST}  ]; then
  echo "${MUSCTEST} does not exist in ${HREF}/util/musc/test. Please check your <test-name>"
  echo "Exiting ..."
  exit 1
fi

echo
echo " ... setting up ${bold}${CONFIG}${normal} system files"

mkdir -p config-sh
cp ${HREF}/config-sh/config.${CONFIG} config-sh/
ln -s config-sh/config.${CONFIG} Env_system

cp ${HREF}/config-sh/submit.${CONFIG} config-sh/
ln -s config-sh/submit.${CONFIG} Env_submit

echo ${HREF} > config-sh/hm_rev
echo ${MUSCTEST} > config-sh/hm_tst
 
echo
echo " ... copying MUSC scripts to ${MUSCHOME}"
cp ${HREF}/util/musc/scr/compile_musc.sh .
cp ${HREF}/util/musc/scr/run_musc.sh .

if [ -d ${HREF}/util/musc/test/${MUSCTEST}/src/ ]; then
  echo
  echo " ... copying ${MUSCTEST} specific source code to ${MUSCHOME}/src"
  mkdir -p src
  ${RSYNC-rsync} -tvaz ${HREF}/util/musc/test/${MUSCTEST}/src/ src/
fi

echo
echo " ... MUSC setup complete."
echo " ... Execute ./compile_musc.sh [ -n <nproc> ] to compile MUSC software"
echo " ... Execute ./run_musc.sh to run a MUSC experiment"
echo

exit 0
