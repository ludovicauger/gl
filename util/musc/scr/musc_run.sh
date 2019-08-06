#!/bin/bash

bold=$(tput bold)
normal=$(tput sgr0)
unline=$(tput smul)

usage() {

PROGNAME=`basename $0`

cat << USAGE

${bold}NAME${normal}
        ${PROGNAME} - Run MUSC, the AHNS Single Column Model.

${bold}USAGE${normal}
        ${PROGNAME} -t <test-name> -n <musc-name-id> -d <musc-data-dir> [ -m ] [ -h ]

${bold}DESCRIPTION${normal}
        MUSC experiments are contained within the MUSC test folder in util/musc/test/<test-name>. MUSC builds are contained in build/<build-name>. 

${bold}OPTIONS${normal}

        -t ${unline}test-name${normal}
           Test name. Directory util/musc/test/<experiment-name> must exist, contains some expt info and possibly namelist files.

        -d ${unline}musc-data-dir${normal}
           Specify PATH to MUSC data directory (downloaded created from https://hirlam.org/trac/raw-attachment/wiki/HarmonieSystemDocumentation/MUSC/muscCY43InputData.tar.gz or direct to other MUSC input files 

        -e ${unline}ecoclimap-data-dir${normal}
           Specify PATH to ECOCLIMAP data (*dat files; the binaries will be created from these)

        -n ${unline}musc-name-id${normal}
           The MUSC experiment ID string, NAME. This identifier is included in MUSC input file names; for example MUSCIN_NAME_XXX.fa.

        -T List available MUSC tests.

        -m ${unline}mppexec-string${normal}
           Specify string to prepend the execution of the MUSC executable. e.g. "mpirun -n 1"

        -l ${unline}run_length${normal}
           Specify the length of the MUSC experiment. Take the forcing you included in the MUSC input files into account when deciding this.

        -N Switch on nudging.

        -h Help! Print usage information.

USAGE
}

#DEBUG set -x
MPPEXEC=DUMMY
DATADIR=DUMMY
ECOCLIMDIR="\$MUSCWORK/lib/src/surfex/ECOCLIMAP"
MUSCTEST=DUMMY
NAME=DUMMY
LISTTESTS=0
EXPTLENGTH=0
MUSCNUDGE=0
USAGE=0

while getopts d:e:t:Tn:m:l:Nh option
do
  case $option in
    d)
       DATADIR=$OPTARG
       ;;
    e)
       ECOCLIMDIR=$OPTARG
       ;;
    t)
       MUSCTEST=$OPTARG
       ;;
    T)
       LISTTESTS=1
       ;;
    n)
       NAME=$OPTARG
       ;;
    m)
       MPPEXEC=$OPTARG
       ;;
    h)
       USAGE=1
       ;;
    l)
       EXPTLENGTH=$OPTARG
       ;;
    N)
       MUSCNUDGE=1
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

#---------------------------------------------------------------------
# The below are checks for various files, choices, settings etc
#----------------------------------------------------------------------- 

# HARMONIE reference version you are using.
if [ ! -f config-sh/hm_rev  ]; then
  echo "config-sh/hm_rev does not exist."
  echo "Have you run musc_setup.sh?"
  echo "Exiting ..."
  exit 1
else
  export HREF=`cat config-sh/hm_rev`
fi

# Working dir - where compiled src will go as well as your outputs
if [ ! -f config-sh/hm_wrk  ]; then
  echo "config-sh/hm_wrk does not exist."
  echo "Have you run musc_compile.sh?"
  echo "Exiting ..."
  exit 1
else
  export MUSCWORK=`cat config-sh/hm_wrk`
fi

# List of available MUSC experiments
if [ ${LISTTESTS} -eq 1 ]; then
  echo "List of available MUSC tests:"
  ls -1d ${HREF}/util/musc/test/* | awk -F"/" '{print $NF}' | sed 's/^/    /g'
  exit 0
fi

if [ ${MUSCTEST} == "DUMMY" ]; then
  usage
  exit 1
fi

if [ ! -d ${HREF}/util/musc/test/${MUSCTEST}  ]; then
  echo "${MUSCTEST} does not exist in ${HREF}/util/musc/test. Please check your <test-name>."
  echo "Exiting ..."
  exit 1
fi

if [ ! -f Env_system ]; then
  echo "Env_system does not exist."
  echo "Have you run musc_setup.sh?"
  echo "Exiting ..."
  exit 1
fi
CONFIG=$( readlink -f Env_system  | xargs basename  | sed "s/config\.//" )

if [ ! -f Env_submit  ]; then
  echo "Env_submit does not exist."
  echo "Have you run musc_setup.sh?"
  echo "Exiting ..."
  exit 1
fi

# The dir where your three MUSCIN* files are stored
if [ "${DATADIR}" == "DUMMY" ]; then
  echo "Please specify ${unline}musc-data-dir${normal} using the -d option"
  echo "Exiting ..."
  exit 1
fi
if [  ! -d ${DATADIR} ]; then
  echo "${DATADIR} does not exist. Please check your -d PATH"
  echo "Exiting ..."
  exit 1
fi

# The dir where your ecoclimap files are stored
if [ "${ECOCLIMDIR}" == "DUMMY" ]; then
  echo "Please specify ${unline}ecoclimap-data-dir${normal} using the -e option"
  echo "Exiting ..."
  exit 1
fi

ECOCLIMDIR=$( eval echo $ECOCLIMDIR )
if [  ! -d ${ECOCLMDIR} ]; then
  echo "${ECOCLIMDIR} does not exist. Please check your -e PATH"
  echo "Exiting ..."
  exit 1
fi

if [ "${NAME}" == "DUMMY" ]; then
  echo "Please specify valid ${unline}musc-name-id${normal} using the -n option"
  FOUNDNAME=`ls ${DATADIR}/MUSCIN_*_atm.fa | sed 's/^.*\(MUSCIN_*\)//' | sed 's/_atm.fa//'`
  echo "Available  musc-name-id:" 
  echo "    ${FOUNDNAME}"
  exit 1
fi

if [ "${EXPTLENGTH}" == 0 ]; then
  echo "Please specify valid ${unline}run_length${normal} using the -l option"
  exit 1
fi

if [ "${MUSCNUDGE}" == "0" ]  ; then
  echo 
  echo "MUSC Nudging OFF"
  echo 
  NUDGE=".FALSE."
elif [ "${MUSCNUDGE}" == "1" ] ; then
  echo 
  echo "MUSC Nudging ON"
  echo
  echo "###########################################################################################"
  echo "INFO ON NUDGING"
  echo "By default temperature, humidity and wind speed nudging is included in the MUSC input files." 
  echo "By default one nudging profile of each is included and a relaxation time of 1 hour"
  echo "The nudging profiles are equal to the profiles of the 3 variables at the initial time-step"
  echo "This means that, by the relaxation time, the profiles are nudged back towards their initial profiles"
  echo "It is possible to edit the nudgings in the musc_convert.sh script. You will also need to edit the"
  echo " settings under nudging in the musc_run.sh script"
  echo "###########################################################################################" 
  NUDGE=".TRUE."
else
  echo "How did we get here????"
  exit 1
fi

MUSCHOME=${PWD}
export EXP=`basename ${PWD}`

#---------------------------------------------
# The following namelist choices may be edited
#---------------------------------------------

TSTEP=60
CROU=NONE #NONE, Z01D, OROT, BE04

LDSL=.TRUE.
LDSH=.TRUE.
LDSV=.TRUE.
LREADAB=.FALSE.

LMICRO=.true.
LOCND2=.true.
LHARATU=.true.
LRADFLEX=.true.
LINTFLEX=.true.

LRAYFM=.true.
LRRTM=.true.
LRAY=.false. #ACRANEB2 scheme
LHLRADUPD=.true.
NRADFR=1
NSW=6 #No. SW bands
NAER=1 # Use of aerosols
NAERHS=1

exp=MUSC
NSTOP=h${EXPTLENGTH} # The length of the expt run
ADVEC=sli

INFILE_PATH=${DATADIR}
iniatm=${INFILE_PATH}/MUSCIN_${NAME}_atm.fa
inisfx=${INFILE_PATH}/MUSCIN_${NAME}_sfx.fa
pgdsfx=${INFILE_PATH}/MUSCIN_${NAME}_pgd.fa

echo
echo " ... Using the following input files:"
echo "         ${iniatm}"
echo "         ${inisfx}"
echo "         ${pgdsfx}"
echo

OUTNAME=${MUSCTEST}_${TSTEP}s_${NSTOP}

TESTDIR=${MUSCWORK}/lib/util/musc/test/${MUSCTEST}
namatm=namelist_atm
namsfx=namelist_sfx

if [ -s ${MUSCHOME}/${namatm} -a -s ${MUSCHOME}/${namsfx} ]; then
  echo
  echo " ... Using namelists supplied in the $MUSCHOME Experiment Directory:"
  echo "         ${namatm}"
  echo "         ${namsfx}"
  echo
else
  if [ -s ${TESTDIR}/${namatm} -a -s ${TESTDIR}/${namsfx} ]; then
     echo
     echo " ... Using namelists supplied in ${TESTDIR} & coping these to $MUSCHOME:"
     echo "         ${namatm}"
     echo "         ${namsfx}"
     echo
     cp ${TESTDIR}/${namatm} .
     cp ${TESTDIR}/${namsfx} .
  else
     echo
     echo " ... Creating namelists in Experiment Directory"
     echo "         ${namatm}"
     echo "         ${namsfx}"
     echo

     # Create Atmospheric and surface namelists

     ./musc_namelist.sh $EXPTLENGTH ## Ulf's MUSC generate script
     ##### In the below we overwrote some namelist settings
     ##### and add in a few extra ones
     #################################################

	sed -i /LMICRO/c\LMICRO="$LMICRO," namelist_atm
	sed -i /LOCND2/c\LOCND2="$LOCND2," namelist_atm
	sed -i /LRRTM/c\LRRTM="$LRRTM," namelist_atm
	sed -i /NAER=/c\NAER="$NAER," namelist_atm
	sed -i /NRADFR/c\NRADFR="$NRADFR," namelist_atm
	sed -i /NSW=/c\NSW="$NSW," namelist_atm
	sed -i /CUSTOP/c\CUSTOP=\"$NSTOP\", namelist_atm
	sed -i /UTSTEP/c\UTSTEP="$TSTEP," namelist_atm
	sed -i /LT_NUDG/c\LT_NUDG="$NUDGE," namelist_atm
	sed -i /LQV_NUDG/c\LQV_NUDG="$NUDGE," namelist_atm
	sed -i /LUV_NUDG/c\LUV_NUDG="$NUDGE," namelist_atm
	sed -i /LHARATU/c\LHARATU="$LHARATU," namelist_atm
	sed -i /LRAYFM/c\LRAYFM="$LRAYFM," namelist_atm
	sed -i /LRAY=/c\LRAY="$LRAY," namelist_atm
	sed -i /LHLRADUPD/c\LHLRADUPD="$LHLRADUPD," namelist_atm
        sed -i /CNMEXP=/c\CNMEXP=\"${exp}\", namelist_atm
	sed -i "/&NAMINTFLEX/a LRADFLEX="$LRADFLEX,"" namelist_atm
	sed -i "/&NAMINTFLEX/a LINTFLEX="$LINTFLEX,"" namelist_atm
	sed -i "/UTSTEP/a TSTEP="$TSTEP,"" namelist_atm
        sed -i "/&NAMPARAR/a NSWB_MNH="$NSW,"" namelist_atm

        if [ "${MUSCNUDGE}" == "1" ] ; then

          NUM_VAR_FORCED=3                     # Default in MUSC file generation is 3 variables - temp, humidity and wind speed
          GEOST_WIND=.false.                   # Set to false if wind components are not in your NUM_VAR_FORCED list
          NUM_EACH_VAR_PROFILE=1               # Set to 1 if you only have 1 of each forcing profile (by default have 1 x T, 1 x QV, 1 x wind speed)
          FORCING_T=1                          # T is the first forcing profile FORC001
          FORCING_QV=2                         # QV is the first forcing profile FORC002
          FORCING_UV=3                         # UV is the first forcing profile FORC003          
          RELAXATION_TIME=3600                 # 1 hour in seconds
        
          # MUSC forcing changes
          sed -i /LSFORC=/c\LSFORC="$NUDGE," namelist_atm
          sed -i /NGFL_FORC/c\NGFL_FORC="$NUM_VAR_FORCED," namelist_atm
          sed -i /LGEOST_UV_FRC/c\LGEOST_UV_FRC="$GEOST_WIND," namelist_atm

          sed -i "/LT_NUDG/a NT_NUDG_DEB="${FORCING_T},"" namelist_atm
          sed -i "/LT_NUDG/a NT_NUDG_NUM="${NUM_EACH_VAR_PROFILE},"" namelist_atm
          sed -i /RELAX_TAUT/c\RELAX_TAUT="${RELAXATION_TIME}," namelist_atm
          
          sed -i "/LQV_NUDG/a NQV_NUDG_DEB="${FORCING_QV},"" namelist_atm
          sed -i "/LQV_NUDG/a NQV_NUDG_NUM="${NUM_EACH_VAR_PROFILE},"" namelist_atm
          sed -i /RELAX_TAUQ/c\RELAX_TAUQ="${RELAXATION_TIME}," namelist_atm

          sed -i "/LUV_NUDG/a NU_NUDG_DEB="${FORCING_UV},"" namelist_atm
          sed -i "/LUV_NUDG/a NUV_NUDG_NUM="${NUM_EACH_VAR_PROFILE},"" namelist_atm
          sed -i /RELAX_TAUU/c\RELAX_TAUU="${RELAXATION_TIME}," namelist_atm

        fi 

	# Needed to run ACRANEB2 radiation
	sed -i '/LRAYFM/a LRSTAER=.FALSE.,' namelist_atm
	sed -i '/LRAYFM/a NRAUTOEV=3,' namelist_atm
	sed -i '/LRAYFM/a NTHRAYFR=-1,' namelist_atm
	sed -i '/LRAYFM/a NSORAYFR=1,' namelist_atm
	sed -i '/LRAYFM/a LRPROX=.F.,' namelist_atm
	sed -i '/LRAYFM/a LRNUMX=.T.,' namelist_atm
	sed -i '/LRAYFM/a NRAY=2,' namelist_atm
	sed -i '/LRAYFM/a LCLSATUR=.TRUE.,' namelist_atm
	sed -i "/LRAYFM/a LRAY="$LRAY,"" namelist_atm
	sed -i '/&NAMPHY3/a FCM_NU_DI=0.,' namelist_atm
	sed -i '/&NAMPHY3/a FCM_NU_DL=0.,' namelist_atm
	sed -i '/&NAMPHY3/a RLAMB_SOLID=0.6,' namelist_atm
	sed -i '/&NAMPHY3/a RMIXD=56.,' namelist_atm
	sed -i '/&NAMPHY3/a RMIXP0=0.5,' namelist_atm

	# A few surface changes
	sed -i /XTSTEP_SURF/c\XTSTEP_SURF="$TSTEP," namelist_sfx
	sed -i /CROUGH/c\CROUGH=\"$CROU\", namelist_sfx
  fi
fi


# Set up the paths for the simulation outputs - make folders if not already there
MUSC_CONSTANTS=${HREF}/const

OUT_PATH=${MUSCWORK}/OUTPUT
WRK_PATH=${MUSCWORK}/rundir$$
test -d $OUT_PATH || mkdir -p  $OUT_PATH
test -d $WRK_PATH || mkdir -p  $WRK_PATH

cd $WRK_PATH

# Copy namelists and input files over to the working directory - files have new names there.

INIFILA=ICMSH${exp}INIT      # Name of input atmospheric file
INIFILS=ICMSH${exp}INIT.sfx  # Name of input surfex file
INIFILP=Const.Clim.sfx       # Name of input PDG file

test -e ${MUSCHOME}/${namatm} || {  echo ; echo ========== ERROR: ${namatm} missing, exiting ============== ; exit ; }  && cp ${MUSCHOME}/${namatm} namprovi
test -e ${MUSCHOME}/${namsfx} || {  echo ; echo ========== ERROR: ${namsfx} missing, exiting ============== ; exit ; }  && cp ${MUSCHOME}/${namsfx} EXSEG1.nam
test -e ${iniatm} || {  echo ; echo ========== ERROR: ${iniatm} missing, exiting ============== ; exit ; }  && cp ${iniatm} ${INIFILA}
test -e ${inisfx} || {  echo ; echo ========== ERROR: ${inisfx} missing, exiting ============== ; exit ; }  && cp ${inisfx} ${INIFILS}
test -e ${pgdsfx} || {  echo ; echo ========== ERROR: ${pgdsfx} missing, exiting ============== ; exit ; }  && cp ${pgdsfx} ${INIFILP}

ln -s $MUSC_CONSTANTS/rrtm_const/* .

MUSCEXE=${MUSCWORK}/lib/bin/MASTERODB
ECOCLIMAPEXE=${MUSCWORK}/lib/bin/CONVERT_ECOCLIMAP_PARAM

if [ ! -s $MUSCEXE ] ; then
  echo "$MUSCEXE doesn't exist. To proceed you need to compile"
  exit 1
fi

if [ ! -s $ECOCLIMAPEXE ] ; then
  echo "$ECOCLIMAPEXE doesn't exist. To proceed you need to compile"
  exit 1
fi

ln -s ${ECOCLIMDIR}/*.dat .
$ECOCLIMAPEXE #converts the ECOCLIMAP*dat to binaries

# Outputting atm namelist to fort.4
cat namprovi | awk '{print $1}' FS=";" > fort.4

# Run HARMONIE MUSC experiment
echo
echo " ... setting up ${bold}${CONFIG}${normal} system environment"
. ${MUSCHOME}/Env_system

if [ "$MPPEXEC" == "DUMMY" ]; then
  # Let's guess MPPEXEC ...
  MPPCOMMAND=`grep \'ZMPPEXEC\' ${MUSCHOME}/Env_submit  | grep "=>" | awk -F"MPPEXEC=" '{print $2}' | awk -F"\"" '{print $2}' | awk '{print $1}' | uniq`
  if [ ! -z ${MPPCOMMAND} ]; then
    MPPEXEC="$MPPCOMMAND -n 1"
  else
    MPPEXEC=""
  fi
  echo
  echo " ... running $MUSCEXE with ${bold}${MPPEXEC}${normal}"
else
  echo
  echo " ... running $MUSCEXE with ${bold}${MPPEXEC}${normal}"
fi

echo
echo " ... running MUSC now"

export DR_HOOK=1
if [ -z "$MPPEXEC" ]; then
  $MUSCEXE > lola 2>&1          || { echo; echo " ... MUSC failed!!! Check log files :"; echo "        ${bold}${PWD}/lola${normal}"; echo "        ${bold}${PWD}/NODE.001_01${normal} "; echo ; exit 1;}
else
  $MPPEXEC $MUSCEXE > lola 2>&1 || { echo; echo " ... MUSC failed!!! Check log files :"; echo "        ${bold}${PWD}/lola${normal}"; echo "        ${bold}${PWD}/NODE.001_01${normal} "; echo ; exit 1;}
fi

echo
echo " ... MUSC complete"
# Moving output from rundir* to its own directory and deleting Rundir*

rm -rf ${OUT_PATH}/${OUTNAME}/
mkdir -p ${OUT_PATH}/${OUTNAME}

mv ICMSH*      ${OUT_PATH}/${OUTNAME}/
mv Out*        ${OUT_PATH}/${OUTNAME}/
mv NODE*       ${OUT_PATH}/${OUTNAME}/
mv lola        ${OUT_PATH}/${OUTNAME}/
mv Const.Clim* ${OUT_PATH}/${OUTNAME}/
mv fort.4      ${OUT_PATH}/${OUTNAME}/
cp ${MUSCHOME}/${namatm}   ${OUT_PATH}/${OUTNAME}/
cp ${MUSCHOME}/${namsfx}   ${OUT_PATH}/${OUTNAME}/

cd ..
rm -rf ${WRK_PATH}

echo
echo "MUSC output data:  ${OUT_PATH}/${OUTNAME}/"
echo "MASTERODB log:     ${OUT_PATH}/${OUTNAME}/NODE.001_01"
echo "STDOUT/STDERR log: ${OUT_PATH}/${OUTNAME}/lola"
echo

exit 0
