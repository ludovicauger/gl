#!/bin/sh
#
# Usage: matchup.sh nproc workdir CCMA_inputdir ECMA_inputdir out_of_core_ECMA
#
set -xeu
set -xeu$S
#
$JA
#
SCRIPT=`basename $0 .sh`
banner $SCRIPT
#
if [ $# -ne 5 ]
then
  echo "Usage: matchup.sh nproc workdir CCMA_inputdir ECMA_inputdir out_of_core_ECMA"
  exit 1
fi
#
#
nproc=$1
WorkDir=$2
CCMA_InputDir=$3
ECMA_InputDir=$4
if [ $5 = yes ] ; then
   out_of_core_ECMA=.T.
else
   out_of_core_ECMA=.F.
fi
Executable=$MATCHUP_EXEC
#
if [ ! -x $Executable ] ; then
  echo "Executable '$Executable' does not exist"
  exit 1
fi
#
cd $WorkDir || exit 1
pwd
#
if [ ! -d $CCMA_InputDir ]
then
  echo "CCMA-input data directory '$CCMA_InputDir' does not exist"
  exit 1
fi
#
if [ ! -d $ECMA_InputDir ]
then
  echo "ECMA-input data directory '$ECMA_InputDir' does not exist"
  exit 1
fi
#
#           Create input file
#

#CENTURY=`date +%Y`
#YYYYMMDD="`expr $CENTURY / 100``expr ${DAYSTAMP} / 100`"
#HHMMSS="`expr ${DAYSTAMP} % 100 - 3`0000"

YYYYMMDDHH=`newdate ${DAYSTAMP} -3`
YYYYMMDD=`substring ${YYYYMMDDHH} 1 8`
HHMMSS="`substring ${YYYYMMDDHH} 9 10`0000"

maxiobuflen=0
if [ "$ARCH" = "CRAY" ] ; then
#   maxiobuflen=`limit -v | grep ^Memory | awk '{print $NF}'`
   maxiobuflen=`ls -lL ${ECMA_InputDir}/ecma.1 | awk '{print $5}'`
fi

cat > fort.4 <<EOF
 &NAM_STDIN
 LOG_FILE='logfile.%p',
 NMLFILE='fort.4',
 NULOUT=0,
 NIN5=5,
 NOUT6=9,
 RUN_TYPE=3,
 VERIFY_RUN=.F.,
   OUT_OF_CORE_ECMA=$out_of_core_ECMA,
   SHUFFLE_CMA=.T.,
   DUPLICATE_CHECK=.T.,
   TIMERANGE_CHECK=.F.,
 NUM_INPUT_FILES=2,
   CMA_INPUT(1:2)='CCMA_in.%p','ECMA_in.%p',
 NUM_OUTPUT_FILES=1,
   CMA_OUTPUT(1:1)='ECMA_out.%p',
 NPROCA=$nprocA,
 NPROCB=$nprocB,
 MAX_MSGLEN=-1,
 MAX_MSGLAG=0,
 NTREE=2,
 LBARRIER=.T.,
 LMERGE=.T.,
 MAX_IOBUFLEN=$maxiobuflen,
 NUM_TIME_SLOTS=1,
   TIME_INIT_YYYYMMDD=$YYYYMMDD,
   TIME_INIT_HHMMSS=$HHMMSS,
   TIME_DELTA_4DVAR=60,
 PRINT_NFIRST_OBS=10,
 /
 &NAM_SORT
   SORT_DATA=.F.,
 /
 &NAM_MATCHUP
   MATCHUP_DATA=.T.,
 /
 &NAM_WT
 /
 &NAM_PTRS
 /
EOF
#
#
#           Assign input files
#
N=1

while [ $N -le $nproc ]
do 
  if [ -f ${CCMA_InputDir}/ccma.$N ] ; then
     $LN_S ${CCMA_InputDir}/ccma.$N CCMA_in.$N
#  else
#     cp ${CFSDir}/zero_cma CCMA_in.$N
  fi
  if [ -f ${ECMA_InputDir}/ecma.$N ] ; then
     $LN_S ${ECMA_InputDir}/ecma.$N ECMA_in.$N
#  else
#     cp ${CFSDir}/zero_cma ECMA_in.$N
  fi
  N=`expr $N + 1`
done
#
# Run match-up
#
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
	if [ -f ECMA_out.$N ] ; then
	  mv ECMA_out.$N ${WorkDir}/ecma.$N
	fi
	N=`expr $N + 1`
   done
   set -e
fi
#
pwd
ls -lLtrg
#
$JAST
#
exit $error_code

