#!/bin/sh
#
# Usage: sort.sh nproc runtype workdir inputdir verify_run collect
#
set -xeu
set -xeu$S
#
$JA
#
SCRIPT=`basename $0 .sh`
#banner $SCRIPT
runtype=$2
banner "${SCRIPT}#$runtype"
#
if [ $# -ne 6 ]
then
  echo "Usage: sort.sh nproc runtype workdir inputdir verify_run collect"
  exit 1
fi
#
#
nproc=$1
runtype=$2
WorkDir=$3
InputDir=$4
verify_run=$5
collect_run=$6
Executable=${SORT_EXEC}_${runtype}
#
if [ ! -x $Executable ] ; then
#  echo "Warning: Executable '$Executable' does not exist"
  Executable=${SORT_EXEC}
fi
if [ ! -x $Executable ] ; then
  LONGEXE=${SORT_EXEC}_${runtype}
  echo "Neither executable '$Executable' nor '$LONGEXE' do not exist"
  exit 1
fi
#
cd $WorkDir || exit 1
pwd
#
if [ ! -d $InputDir ]
then
  echo "Input data directory '$InputDir' does not exist"
  exit 1
fi
#
#           Set runtype specific things
#
if [ $runtype -ne 1 -a $runtype -ne 2 ] ; then
   echo "Runtype must be 1 or 2"
   exit 1
fi

if [ $runtype = 1 ] ; then
   CMA=ECMA
   cma=ecma
elif [ $runtype = 2 ] ; then
   CMA=CCMA
   cma=ccma
fi

if [ $verify_run = yes ] ; then
   VERIFY_RUN=.T.
else
   VERIFY_RUN=.F.
fi

if [ $collect_run = yes ] ; then
   COLLECT_NODE=1
else
   COLLECT_NODE=-1
fi

#
#           Create namelist file
#

set +e
: ${NAMOBSORT_1:=/home/mp/mps/public/NAMOBSORT_1}
export NAMOBSORT_1
: ${NAMOBSORT_2:=/home/mp/mps/public/NAMOBSORT_2}
export NAMOBSORT_2

[ -f "${NAMOBSORT_1}" ] && cp ${NAMOBSORT_1} NAMOBSORT_1
[ -f "${NAMOBSORT_2}" ] && cp ${NAMOBSORT_2} NAMOBSORT_2

set -e

ps_header="`dirname $0`/ps_header"
if [ -f $ps_header ] ; then
   cp $ps_header ps_header
else
   $LN_S /dev/null ps_header
fi
ps_coast="`dirname $0`/ps_coast"
if [ -f $ps_coast ] ; then
   cp $ps_coast ps_coast
else
   $LN_S /dev/null ps_coast
fi

#CENTURY=`date +%Y`
#YYYYMMDD="`expr $CENTURY / 100``expr ${DAYSTAMP} / 100`"
#HHMMSS="`expr ${DAYSTAMP} % 100 - 3`0000"

YYYYMMDDHH=`newdate ${DAYSTAMP} -3`
YYYYMMDD=`substring ${YYYYMMDDHH} 1 8`
HHMMSS="`substring ${YYYYMMDDHH} 9 10`0000"

#cat > fort.4 <<EOF
# &NAM_STDIN
# LOG_FILE='logfile.%p',
# NMLFILE='NAMLIS',
# NULOUT=0,
# NIN=5,
# NOUT6=9,
# /
#EOF

cat > fort.4 <<EOF
 &NAM_STDIN
 LOG_FILE='logfile.%p',
 NMLFILE='fort.4',
 NULOUT=0,
 NIN5=5,
 NOUT6=9,
 RUN_TYPE=$runtype,
 VERIFY_RUN=$VERIFY_RUN,
   SHUFFLE_CMA=.T.,
   SHUFFLE_BUFR=.T.,
   DUPLICATE_CHECK=.T.,
   TIMERANGE_CHECK=.T.,
   CLUSTER_CHECK=.T.,
   CLUSTER_TOL=10000,
   TIMECLUSTER_CHECK=.T.,
 NUM_INPUT_FILES=1,
   CMA_INPUT(1:1)='${CMA}_in.%p',
   BUFR_INPUT(1:1)='BUFR_in.%p',
 NUM_OUTPUT_FILES=1,
   CMA_OUTPUT(1:1)='${CMA}_out.%p',
   BUFR_OUTPUT(1:1)='BUFR_out.%p',
 NPROCA=$nprocA,
 NPROCB=$nprocB,
 MAX_MSGLEN=-1,
 MAX_MSGLAG=0,
 NTREE=2,
 LBARRIER=.T.,
 LMERGE=.T.,
 MAX_IOBUFLEN=-1,
 NUM_TIME_SLOTS=7,
   TIME_INIT_YYYYMMDD=$YYYYMMDD,
   TIME_INIT_HHMMSS=$HHMMSS,
   TIME_DELTA_4DVAR=60,
 PRINT_NFIRST_OBS=10,
 /
 &NAM_SORT
   SORT_DATA=.T.,
   COLLECT_NODE=$COLLECT_NODE,
   WRITE_IFS=.T.,
     IFS_FILE='obs_boxes',
   WRITE_MAP=.F.,
     PS_MACROS(1:2)='ps_header','ps_coast',
 /
 &NAM_MATCHUP
   MATCHUP_DATA=.F.,
 /
 `cat NAMOBSORT_$runtype`
EOF

# Estrade/2-Oct-96

cat > /dev/null <<EOF
 &NAM_STDIN
   LOG_FILE='logfile.%p',
   NMLFILE='fort.4',
   NULOUT=0,
   NIN5=5,
   NOUT6=6,
   RUN_TYPE=2,
   SHUFFLE_CMA=.T.,
   DUPLICATE_CHECK=.T.,
   TIMERANGE_CHECK=.F.,
   NUM_INPUT_FILES=1,
   CMA_INPUT(1:1)='../blacklist/ccma.%p',
   NUM_OUTPUT_FILES=1,
   CMA_OUTPUT(1:1)='cmaout.%p',
   NPROCA=2,
   NPROCB=1,
   MAX_MSGLEN=1000000,
   MAX_MSGLAG=0,
   NTREE=2,
   LBARRIER=.T.,
 /
 &NAM_SORT
   SORT_DATA=.T.,
   COLLECT_NODE=-1,
   WRITE_IFS=.T.,
   IFS_FILE='obs_boxes',
 /
 &NAM_MATCHUP
 /
 &NAM_WT
 /
 &NAM_PTRS
 /
EOF

cat > /dev/null <<EOF
 &NAM_WT
 CWTLABEL='CMA_SORT (by Heikki J. 29/6/95)', 
 NWTMETHOD=3,
 NWTPARAM=7, NWT=17,
 WTSCALING=100,
 WTLIST(1:119)=
  1, 11, 0.1, 1, 0.1, 1,  1,
  1, 14, 0.1, 1, 0.1, 1,  1,
  1, 21, 0.1, 1, 0.1, 4,  1,
  1, 22, 0.1, 1, 0.1, 4,  1,
  1, 23, 0.1, 1, 0.1, 4,  1,
  1, 24, 0.1, 1, 0.1, 4,  1,
  2, -1, 0.1, 1, 0.1, 3,  1,
  3, -1, 0.1, 1, 0.1, 2,  1,
  4, -1, 0.1, 1, 0.1, 4,  1,
  5, -1, 1.5, 1, 0.5, 5, 15,
  6, -1, 0.6, 1, 0.5, 2, 15,
  7, 86, 1.0, 1, 0.1, 1, 40,
  7,186, 1.0, 1, 0.1, 1, 40,
  7, -1, 1.0, 1, 0.1, 1, 40,
  8, -1, 0.1, 1, 0.1, 1,  1,
  9, -1, 0.3, 1, 0.1, 2,  1,
 -1, -1, 0.1, 1, 0.1, 1,  1,
 /
EOF
#
#           Assign input files
#
N=1

if [ $runtype = 1 ] ; then

while [ $N -le $nproc ]
do 
  if [ -f ${InputDir}/${cma}.$N ] ; then
     $LN_S ${InputDir}/${cma}.$N ${CMA}_in.$N
#  else
#     cp ${CFSDir}/zero_cma ${CMA}_in.$N
  fi
  if [ -f ${InputDir}/bufr.$N ] ; then
    $LN_S ${InputDir}/bufr.$N BUFR_in.$N
#  else
#    cp ${CFSDir}/zero_bufr BUFR_in.$N
  fi
N=`expr $N + 1`
done

elif [ $runtype = 2 ] ; then

while [ $N -le $nproc ]
do 
  $LN_S ${InputDir}/${cma}.$N ${CMA}_in.$N
  N=`expr $N + 1`
done

fi
#

#
# C90 had problems to find the NAMLIS !! ldcaching ??
#
if [ -x /etc/ldsync ] ; then
/etc/ldsync
fi

abort=no
$RUN_PARALLEL $Executable $nproc ||  abort=yes
#
#           1.3.1 Abort handling
#
error_code=0
pwd
ls -ltrg
if [ $abort = yes ]
then
   error_code=1
else
   set +e
   N=1
   while [ $N -le $nproc ]
   do
	if [ -f ${CMA}_out.$N ] ; then
	  mv ${CMA}_out.$N ${WorkDir}/${cma}.$N
	fi
	if [ -f BUFR_out.$N ] ; then
	  mv BUFR_out.$N ${WorkDir}/bufr.$N
	fi
	N=`expr $N + 1`
   done
   set -e
fi
#
pwd
ls -lLtrg
#
#
$JAST
#
#
if [ $verify_run = trigger -a $abort = no ] ; then
  set +e
  mkdir verify_run
  set -e
  cd verify_run
  banner "Verify-run"
#
#           Assign input files
#
  WorkDir=.
  InputDir=..

  $0 $nproc $runtype $WorkDir $InputDir yes
  error_code=$?
  if [ $error_code -ne 0 ] ; then
     echo '>>> Verify-run failed <<<'
  fi
  cd ..
fi
#
exit $error_code

