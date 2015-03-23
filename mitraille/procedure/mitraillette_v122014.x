#!/bin/ksh
#

#=============================================================================
#|            PORTABLE MITRAILLETTE. VERSION December 2014                   |
#|            Designed to validate cycle CY41T1                              |
#=============================================================================

# Specifiy and store the current directory
MITRA_HOME=`pwd`
echo MITRA_HOME=$MITRA_HOME > mitra_home_location
MTR_LOC_FILE=$MITRA_HOME/mitra_home_location

# Host specific settings

# Rename any digits in hostname (translating "hpce0105" to "hpce")
## HOST=`uname -n | tr -d "[:digit:]"`
HOST=$STATION

# Get the configuration
. ${SHOME}/mitraille/protojobs_v122014/$HOST/config

MONOHEADER=$REF_JOBSDIR/$HOST/monoheader
MULTIHEADER=$REF_JOBSDIR/$HOST/multiheader
JOBTRAILER=$REF_JOBSDIR/$HOST/jobtrailer

# Set up the experiment ID and the resource file
typeset -Z4 MITRA_PID
typeset -Z4 MITRA_PID1
if [ ! -f $HOME/.mitrc ] ; then
  cat > $HOME/.mitrc <<BASTA
# the next chain ID
MITRA_PID=0002

# do you rather want to have the chains IDs
# given by the process id (like before)?
MITRA_IDbyPID=false
BASTA
  MITRA_PID=1
else
  . $HOME/.mitrc
  if [ "$MITRA_IDbyPID" = "true" ] ; then
    MITRA_PID=$$
  else
    [ -n "$MITRA_PID" ] || { echo "MITRA_PID variable is missing in \$HOME/.mitrc"  ; exit 1 ; }
    if [ $MITRA_PID -le 9999 ] ; then MITRA_PID1=$(($MITRA_PID + 1)) ; else MITRA_PID1=1 ; fi
    sed -e "s/MITRA_PID=${MITRA_PID}/MITRA_PID=${MITRA_PID1}/" $HOME/.mitrc > .mw$$ && \mv .mw$$ $HOME/.mitrc
  fi
fi
# eventually take the namelist directory from .mitrc file
[ -n "$MITRA_NAMDIR" ] && REF_NAMDIR=$MITRA_NAMDIR
set +x

LOG_MIT=$(pwd)/mitraillette.o${MITRA_PID}
echo "\n ********************************************************" | tee -a ${LOG_MIT}
echo " **M_INFO   ** BEGINNING OF mitraillette.x ( id = ${MITRA_PID} )" | tee -a ${LOG_MIT}
echo " ********************************************************\n" | tee -a ${LOG_MIT}


#---------------------------------------------------------------------------------------------------------
# 0. Arguments tests
#---------------------------------------------------------------------------------------------------------

#
# directories - cycle - information
#
CYCLE=$1
PRO_FILE=$2
CLOPTIONDM=$3
WHOAMI=`logname`

if [ "$CLOPTIONDM" = multi ] ; then
  echo " "
  echo " Multi-processor jobs only "
  echo " "
elif [ "$CLOPTIONDM" = mono ] ; then
  echo " "
  echo " Mono-processor jobs only "
  echo " "
elif [ "$CLOPTIONDM" = all ] ; then
  echo " "
  echo " Mono and Multi-processor jobs "
  echo " "
else
  echo " "
  echo " Wrong value for CLOPTIONDM "
  echo " Allowed values are mono, multi or all "
  echo " "
fi

case $# in
1) if [ "$CYCLE" != '?' ] ; then
    echo "\n **M_ERROR  ** If one argument used then" | tee -a ${LOG_MIT}
    echo "               it must be '?', please !" | tee -a ${LOG_MIT}
    echo "               See informations below...\n" | tee -a ${LOG_MIT}
    CYCLE="?"
   fi ;;
3) cycle=`echo $CYCLE | tr [A-Z] [a-z]`
   LOCAL_DIR=`pwd`
   if [ "$LOCAL_DIR" != "$MITRA_HOME" ] ; then
    echo "\n **M_ERROR  ** Please create your local directory name : mitraille" | tee -a ${LOG_MIT}
    echo "LOCAL_DIR=$LOCAL_DIR MITRA_HOME=$MITRA_HOME" | tee -a ${LOG_MIT}
    echo "               ( for mitraillette and test.ref files and CYCLE jobs directory )" | tee -a ${LOG_MIT}
    echo "               See informations below...\n" | tee -a ${LOG_MIT}
    CYCLE="?"
   else
    if [ ! -d "$LOCAL_DIR/$cycle" ] || [ ! -a "$PRO_FILE" ] || [ $CLOPTIONDM != mono -a $CLOPTIONDM != multi -a $CLOPTIONDM != all ] ; then
     echo "\n **M_ERROR  ** If three arguments used then" | tee -a ${LOG_MIT}
     echo "               the first must be an existing directory named CYCLE" | tee -a ${LOG_MIT}
     echo "               in upper case characters format," | tee -a ${LOG_MIT}
     echo "               the second must be an existing file (PRO_FILE format)," | tee -a ${LOG_MIT}
     echo "               and the third must define the parallel character of the job,  please !" | tee -a ${LOG_MIT}
     echo "               See informations below...\n" | tee -a ${LOG_MIT}
     CYCLE="?"
    else
     echo "\n **M_INFO   ** Arguments are valid, Go ahead !\n" | tee -a ${LOG_MIT}
    fi
   fi ;;
*) echo "\n **M_ERROR  ** One or three arguments needed, please !" | tee -a ${LOG_MIT}
   echo "               See informations below...\n" | tee -a ${LOG_MIT}
   CYCLE="?" ;;
esac

if [ "$CYCLE" = '?' -o "$CYCLE" = '-?' -o "$CYCLE" = '-h' -o "$CYCLE" = '-help' -o "$CYCLE" = '--h' ] ; then
cat << EOCAT | tee -a ${LOG_MIT}
#*****************
# LA MITRAILLETTE
#
#  C. Fischer *Meteo-France/CNRM/GMAP*
#   original du 18 juin 1999 
#   modification du 8 au 24 mars 2004 par A. Dziedzic:
#    - ajout de AQ1T (Q en pt de grille)
#    - ajout de AG1O (ancien AG1T)
#    - modifications AN1S, AN1E (d3 et d4) 
#    - ajout de AN1P (d3 et d4, avec PC)
#    - ajout de AM1P (d4, avec PC)
#    - modifications AN2S (ajout d3 et d4)
#    - modifications AN2S (pour d0,LGWADV,LRDBBC)
#    - modifications AN2P (d3 et d4, avec PC)
#    - modifications AG1T (ajout B-level et LMPOFF=.T.,.F.)
#    - modifications du script avec $CONDLMPOFF
#   modification du 21 Dec 2004 par K. Yessad:
#    - possibilite de ne faire que les jobs "mono" ou "multi".
#   modification du 11 Jan 2005 par K. Yessad:
#    - elimination de certaines validations inutiles ou obsoletes
#      (par ex: RCMSLP0=0 en SL2TL, NPDVAR=0, NVDVAR=0).
#    - ajout de certaines configurations
#      AH1E: LVERCOR=T
#      AH1S: LVERCOR=T
#            LSLHD=T
#      AH1T: LVERCOR=T
#            Elements finis
#            LSLHD=T
#      AN1S: LRDBBC=T
#      AN1P: LRDBBC=T
#   modification du 02 Mar 2005 par K. Yessad:
#    - ajout de certaines configurations
#      AN1P: LGWADV=T
#    - AN1E avec d3: LPC_FULL au lieu de LPC_OLD.
#    - AN5E et AN4E mis a la fin.
#   modification of 10 June 2005 by M. Janousek:
#    - experiment ID is an incremental number controlled
#      by the resource file \$HOME/.mitrc
#    - embedding test.ref and clean files into the main script
#    - AROME AN1R and AM1R tests introduced
#    - MYOWNBIN can now contain the full pathname
#   modification of 15 June 2005 by M. Jerczynski:
#    - e923 job AXCX
#   modification of 07 December 2006 by G. Boloni
#    - add AH5T (test of e501 with SL advection)
#   modification of 14 Feb 2007 by K. Yessad
#    - remove all references to ND4SYS.
#    - correct false comments.
#    - update the name of scripts.
#    - neutralise obsolete tasks AM1R, AN1R, AXCX (now under OLIVE).
#    - neutralise obsolete tasks AN5E, AN4E.
#   modification of 8 Feb 2007 by P. Saez
#    - NEC release of mitraillette.x, prototype scripts and memtable
#    - Note that MYOWNBIN (if used) must now be given with complete PATH in PRO_FILE file (EXECDIR is deleted).
#    - cleaning and correcting a few bugs, add a final job to archive work.
#   modification of 27 Mar 2007:
#    - introduce ALARO (AA1T) configuration.
#    - introduce E401 SL2TL (AH4T) configuration.
#   modification of 04 Apr 2007:
#    - restore some AXCX (e923) configurations.
#   modification of 24 Apr 2008 by Tomas Wilhelmsson
#    - made portable to ECMWF HPCE
#   modification of 01 Aug 2008:
#    - update to use new NH configurations, cy33t0_op1 oper, L60 files.
#   modification of 31 Oct 2008 by Ulf Andrae
#    - (re)port to ECMWF HPCE / SMHI Linux cluster
#   modification of 14 Jan 2009 by P. Saez:
#    - Cleaning + Scripts are now created in the same order of the PROFILE file.
#   spring 2010 complete revision
#   spring 2011 complete revision
#   september 2011 revision (physics cy36t1_op2)
#   december 2011 revision (add AC1T, AC1U, AXSX, AXSY)
#   june 2012 revision
#   april 2013 revision
#   july 2013 revision (porting on BULL)
#   august 2013 revision (porting on BULL)
#   january 2014 revision (removal of command line)
#   april 2014 revision (merge mitrarp/mitraillette environments)
#   december 2014 revision
#*****************
#
#  Usage :  mitraillette.x CYCLE PRO_FILE mono|multi|all
#           mitraillette.x ?
#
#  Localisation        : [machine] ~yessadk/mitraille/mitraillette.x
#
#*****************
#  Script used to test a list of ARPEGE, ALADIN, AROME, ALARO configurations.
#  This script uses job chaining; when a job ends, it automatically sends the following job.
#  "mitraillette" starts sequence itself, then each job launches script "test.x${MITRA_PID}" which
#   allows to chain "qsub" in the appropriate directory (matching with cycle to be validated).
#  "mitraillette" fills files "rank_file.x${MITRA_PID}" and "rank_last.x${MITRA_PID}"; it reads
#   configurations to be validated in a file named PRO_FILE.
#  Finally, "mitraillette" provides a file named "log_file_$CYCLE_${MITRA_PID}" under directory "$MITRA_HOME":
#   this file provided the set of configurations asked for in tests with their order number.

#---------------------------------------------------------------------------
#  User must do the non-automatic following actions:
#   * create file PRO_FILE.
#   * execute "mitraillette.x CYCLE PRO_FILE mono" (monoproc validation) or
#     "mitraillette.x CYCLE PRO_FILE multi" (multiproc validation).
#     CYCLE name should be in capital letters and should match the directory [cycle]
#     (in lowercase letters, under "$MITRA_HOME") where jobs are stored.

#---------------------------------------------------------------------------
#  Where are stored input data?
#---------------------------------------------------------------------------
#
#----------------------------------------
#  * Fichiers ICMSH : ~yessadk/anal_a_mitraille/
#
#----------------------------------------
#  * Namelists : ~yessadk/mitraille/namelist/[cycle]
#    A new directory must be created for namelists at each new cycle.
#    Namelists may contain some character chains which can be substituted by scripts.
#
#----------------------------------------
#  * Protojobs scripts : ~yessadk/mitraille/protojobs_v122014
#
#---------------------------------------------------------------------------
#  Nomenclature of output names: O[A][B][n][C][iii] for LAM models:
#---------------------------------------------------------------------------
#
# [A]  ---  domain
#       A      limited area
#       G      global ( not applied )
# [B]  ---  dynamics/physics
#       A      hydrostatic with ALARO physics for non-linear trajectories
#       I      hydrostatic with HIRLAM physics for non-linear trajectories
#       B      hydrostatic with ALADIN physics for non-linear trajectories (rotated Mercator domain PAMPA)
#       C      hydrostatic with ALADIN physics for non-linear trajectories (rotated Mercator domain GRANLMRT)
#       H      hydrostatic adiabatic for non-linear trajectories
#       G           ""     with physics for non-linear trajectories
#       N      non-hydrostatic adiabatic for non-linear trajectories
#       M           ""         with physics for non-linear trajectories
#       Q      hydrostatic with physics, variable Q in grid point
#       R      non-hydrostatic with AROME physics for non-linear trajectories: small domain
#       S      non-hydrostatic with AROME physics for non-linear trajectories: large domain
#       X      not applicable to choosen configuration
# [n]  ---  configuration
#       1      E001
#       2      plane-vertical ALADIN
#       4      E401
#       5      E501
#       6      E601
#       8      E801
#       9      E927 / EE927
#       C      E923 / Clim files preparation
#       F      Fullpos
#       M      Use fullpos to make SURFEX surface files
#       I      Incremental DFI
#       S      E923 / Clim files preparation for SURFEX
#       U      1D ALADIN
# [C]  ---  advection scheme or some other features
#       E      eulerian
#       S      3tl semi-lagrangian
#       T      2tl semi-lagrangian
#       C      without coupling files
#       X      not applicable to choosen configuration
#       Y      not applicable to choosen configuration
# [iii]  ---  job rank within chain: integer number I3.3

#---------------------------------------------------------------------------
#  Nomenclature of output names: O[A][B][n][C][iii] for global models:
#---------------------------------------------------------------------------

# [A] ---  configuration
#       A       adiabatic configuration 001
#       M       diabatic configuration 001
#       F       FULL-POS
#       4       configuration 401
#       5       configuration 501
#       6       configuration 601
#       8       configuration 801
#       C       other configuration
# [B]  ---  hydro/non hydro
#       H       hydrostatic
#       N       non-hydrostatic
#       P       FULL-POS
# [n]  ---
#       E       eulerian (if [B]=H or N)
#       S       SL3TL    (if [B]=H or N)
#       L       SL2TL    (if [B]=H or N)
# [C]  ---  allows to distinguish jobs
# [iii]  ---  job rank within chain: integer number I3.3
#
#**************************************************************************

Well, in a brief:
1) Make your PRO_FILE text file containing lines
xxxx ref_exe your_exe
where xxxx = mitraillette configuration to run
      ref_exe = reference binary (to be obtained by gget)
      your_exe = full path to your binary (optional)
2) Make directory \$MITRA_HOME/cycle/
3) If you want to have your own prototype scripts copy them to
\$MITRA_HOME/cycle/
4) If you need your own namelists have them in a directory
like somenamelistdirectory/cycle/
5) If any of 3 or 4 is the case ame your copy of mitraillette.x
and put your directories with scripts and/or namelists to the
beginning of the script.
6) Run mitraillette.x CYCLE yourPRO_FILE mono|multi|all
where CYCLE is cycle in upper-case.
7) Your chain scripts will have been created in \$MITRA_HOME/cycle/.
Run \$MITRA_HOME/test.xNNNN where NNNN is the chain ID (a number)
to start the chain of jobs.

EOCAT
exit 0
fi


#---------------------------------------------------------------------------------------------------------
# 1. Initialisations
#---------------------------------------------------------------------------------------------------------

#
# binaries - directories
#
#
# startup

getjob () {
if [ -f $MITRA_HOME/$cycle/$2 ] ; then
  eval $1=$MITRA_HOME/$cycle/$2
else
  eval $1=$REF_JOBSDIR/$2
fi
}

getmem () {
eval $1=$(awk "\$1==\"$2\" { print \$$(($3+1)) }" $REF_JOBSDIR/$HOST/memtable )
}

gettime () {
eval $1=$(awk "\$1==\"$3\" { print \$2 }" $REF_JOBSDIR/$HOST/timetable )
eval $2=$(awk "\$1==\"$3\" { print \$3 }" $REF_JOBSDIR/$HOST/timetable )
}

function set_job 
{
strJOB_NAME=$1
strCODE_NAME=$2
strCOMMENT=$3
strLIST=$4
strCOMMENT2=$5

# We distinguish between NBPROCT which matches the namelist variable "NPROC",
#  and NBPROCS which is the total number of processors which appears in the job header (NBPROCS >= NBPROCT).
getjob JOB $strJOB_NAME
for AB in $strLIST ; do
  NBPROCS=`echo $AB | cut -c3-4 | awk '{printf("%d",$0)}'` # total number of processors
  NBPROCA=`echo $AB | cut -c1-2 | awk '{printf("%d",$0)}'` # matches with namelist variable "NPROC_IO"
  NBPROCT=$(( $NBPROCS - $NBPROCA ))                       # matches with namelist variable "NPROC"
  NBPROCB=9999 # currently not used, could be affected to a new feature in the future
  NBNODES=`echo $AB | cut -c5-6 | awk '{printf("%d",$0)}'`
  NBPRSNO=$(( $NBPROCS / $NBNODES ))
  NB_THREADS=`echo $AB | cut -c7-8 | awk '{printf("%d",$0)}'`
  [ $NBPROCS = 1 ] && JOBHEADER=$MONOHEADER   || JOBHEADER=$MULTIHEADER
  getmem job_maxmem $strJOB_NAME $NBPROCS
  gettime job_walltime job_cputime $strJOB_NAME
  cat $JOBHEADER $REF_JOBSDIR/$HOST/config $MTR_LOC_FILE $JOB $JOBTRAILER | \
  sed  -e "s/jobname/O${strCODE_NAME}/" -e "s/seqn/$seqn/" \
       -e "s/nb_procs/${NBPROCS}/" -e "s/nb_proct/${NBPROCT}/" -e "s/nb_proca/${NBPROCA}/" -e "s/nb_procb/${NBPROCB}/" \
       -e "s/nb_nodes/${NBNODES}/" \
       -e "s/nb_prsno/${NBPRSNO}/" \
       -e "s/nb_thrd/${NB_THREADS}/" \
       -e "s/extension/${extension}/" \
       -e "s/domaine/${domaine}/" \
       -e "s/job_maxmem/$job_maxmem/" -e "s/job_walltime/$job_walltime/" -e "s/job_cputime/$job_cputime/" \
       -e "s/v_cycle/$CYCLE/" -e "s/gourou_bin/$GL_EGCO/" -e "s/my_own_bin/$UL_MOWN/" \
       -e "s/nam_path/$nam_path/" -e "s/mitra_pid/$MITRA_PID/" \
       > ${JOB_DIR}/chainjob_$seqn
  echo "$seqn : ${strCODE_NAME}; ${strCOMMENT}; dm${NBPROCS}; $NBNODES nd; $NB_THREADS td;" >> $LOG_FILD
  echo "${strCODE_NAME} g_lib = $GL_EGCO u_lib = $UL_MOWN : ${strCOMMENT2} nb_procs = $NBPROCS nb_nodes = $NBNODES rank = $seqn" >> $LOG_FILE
  seqn=$(( $seqn + 1 ))
done # AB
}
#end function set_job

#
# create directory for receiving historical output files
#
echo "\n **M_INFO   ** Creating directory OUTPUT_FILES/$CYCLE on WORKDIR $WORKDIR \n" | tee -a ${LOG_MIT}

if  [ ! -d ${WORKDIR}/OUTPUT_FILES ]
then
 mkdir ${WORKDIR}/OUTPUT_FILES
fi

if  [ ! -d ${WORKDIR}/OUTPUT_FILES/${CYCLE} ]
then
 mkdir ${WORKDIR}/OUTPUT_FILES/${CYCLE}
fi
#
# initialize chaining
#
LOG_FILD=${LOCAL_DIR}/log_fild_${CYCLE}_${MITRA_PID}
> $LOG_FILD
LOG_FILE=${LOCAL_DIR}/log_file_${CYCLE}_${MITRA_PID}
> $LOG_FILE

echo 00 > rank_file.x${MITRA_PID}

JOB_DIR="${JOB_LOC}/${cycle}/mitraille_${MITRA_PID}"
mkdir -p $JOB_DIR
echo "\n **M_INFO   ** Created directory $JOB_DIR \n" | tee -a ${LOG_MIT}
#
##############################################################################################
# Preparing last job to solve the "qcat -n" bug at the end (old version).
##############################################################################################
getmem job_maxmem endjob 1
gettime job_walltime job_cputime endjob
sed  -e "s/jobname/endjob/" -e "s/seqn//" \
     -e "s/job_maxmem/$job_maxmem/" -e "s/nb_thrd/1/" \
     -e "s/job_walltime/$job_walltime/" -e "s/job_cputime/$job_cputime/" \
     $MONOHEADER > job_end.x${MITRA_PID}
cat >> job_end.x${MITRA_PID} <<PEOF

#waiting for last listing
sleep 30
cd ${MITRA_HOME}
./test.x${MITRA_PID}
PEOF
cat $JOBTRAILER >> job_end.x${MITRA_PID}
##############################################################################################
cat > test.x${MITRA_PID} <<BASTA
#!/bin/ksh

# This script submits the next partial job of the mitraillette chain
# or closes the whole chain

typeset -Z3 ncurrent
read ncurrent < ${MITRA_HOME}/rank_file.x${MITRA_PID}
read nlast < ${MITRA_HOME}/rank_last.x${MITRA_PID}
if [ "\$ncurrent" -eq 0 ] ; then
    echo "\\n *****************************************************" | tee -a ${LOG_MIT}
    echo " **T_INFO   ** BEGINNING OF \$0 ( rank = 1 )" | tee -a ${LOG_MIT}
    echo " *****************************************************\\n" | tee -a ${LOG_MIT}
else
    echo "\\n **T_INFO   ** Beginning of partial \$0 ( rank = \${ncurrent} )\\n" | tee -a ${LOG_MIT}
fi

if [ \$ncurrent -gt \$nlast ] ; then
    echo "-9" >${MITRA_HOME}/rank_file.x${MITRA_PID} 
    $SUBMIT job_end.x${MITRA_PID}
    exit 0
elif [ \$ncurrent -eq -9 ] ; then
    # this is the last task of the chain
    # dump the last job output and pack the directory with all outputs
    MIT_DIR=mitraille_${MITRA_PID}
    \\cp $LOG_FILE $JOB_DIR
    echo "               go ahead for compacting \$MIT_DIR directory\\n" | tee -a ${LOG_MIT}
    cd $cycle
    echo "\\n **T_INFO   ** Compressing \$MIT_DIR directory \\n" | tee -a ${LOG_MIT}
    tar cvf \${MIT_DIR}.tar \${MIT_DIR} | tee -a ${LOG_MIT}
    gzip \${MIT_DIR}.tar
#    /usr/local/bin/ftput -q \${MIT_DIR}.tar.gz OUTPUT_FILES/$CYCLE/\${MIT_DIR}.tar.gz
    cp \${MIT_DIR}.tar.gz ${WORKDIR}/OUTPUT_FILES/${CYCLE}/\${MIT_DIR}.tar.gz
    
    cd ..
    ## echo "\\n **T_INFO   ** Cleaning temporary files\\n" | tee -a ${LOG_MIT}
    ## rm -f rank_file.x${MITRA_PID} rank_last.x${MITRA_PID} test.x${MITRA_PID}
    echo "\\n ***********************************************" | tee -a ${LOG_MIT}
    echo " **T_INFO   ** END OF \$0 ( rank = \${nlast} )" | tee -a ${LOG_MIT}
    echo " ***********************************************\\n" | tee -a ${LOG_MIT}
else
    cd $JOB_DIR
    until [ -f chainjob_\$ncurrent -o \$ncurrent -gt \$nlast ] ; do
      #if the chain job does not exist advance ncurrent by one
      ncurrent=\$(( \$ncurrent + 1 ))
    done
    if [ \$ncurrent -le \$nlast ] ; then
      echo "\\n **T_INFO   ** Submit chainjob rank \$ncurrent \\n" | tee -a ${LOG_MIT}
      $SUBMIT chainjob_\$ncurrent
      C_NN=\$ncurrent
      ncurrent=\$(( \$ncurrent + 1 ))
      echo "\\n **T_INFO   ** Increment rank_file.x${MITRA_PID} to \${ncurrent} \\n" | tee -a ${LOG_MIT}
      echo \$ncurrent > ${MITRA_HOME}/rank_file.x${MITRA_PID}
      echo "\\n **T_INFO   ** Partial end of \$0 ( rank = \${C_NN} )\\n" | tee -a ${LOG_MIT}
    else
      #if ncurrent goes above nlast rerun this script recursively in order to perform
      #the chain closing and cleaning
      echo \$ncurrent > ${MITRA_HOME}/rank_file.x${MITRA_PID}
      eval \$0
    fi
fi
BASTA
##############################################################################################

chmod 755 test.x${MITRA_PID}
echo "\n **M_INFO   ** Chaining script test.x${MITRA_PID} updated for cycle $CYCLE \n" | tee -a ${LOG_MIT}
#
# count for job number (used for chaining submissions in test.x)
#
cd $cycle
typeset -Z3 seqn=0

#Environment variable ENV_MIT_SEQN can be used to set the "seqn" number to a number > 0
if [ "$ENV_MIT_SEQN" != "" ]
then
 typeset -Z3 seqn=$ENV_MIT_SEQN
fi
echo "\n **M_INFO   ** Historical log on file $LOG_FILE \n" | tee -a ${LOG_MIT}
echo "\n **M_INFO   ** Making scripts for validation \n" | tee -a ${LOG_MIT}


#---------------------------------------------------------------------------------------------------------
# 2. Preparation of all the scripts for validation 
#---------------------------------------------------------------------------------------------------------

# Processors and nodes
#---------------------
#Mask:
# NBPROCA with 2 char
# NBPROCS with 2 char
# NB_NODES with 2 char
# NB_THREADS with 2 char
if [ $CLOPTIONDM = multi ] ; then
  cllist1=""                      # used for tasks validated with 1 proc only
  cllistab="00080206"
  cllistabbig="00321612"
  cllistabiobig="04321612"        # used for tasks validated with several procs only
elif [ $CLOPTIONDM = mono ] ; then
  cllist1="00010124"              # used for tasks validated with 1 proc only
  cllistab="00010124"
  cllistabbig="00010124"
  cllistabiobig=""                # used for tasks validated with several procs only
elif [ $CLOPTIONDM = all ] ; then
  cllist1="00010124"              # used for tasks validated with 1 proc only
  cllistab="00010124 00080206"
  cllistabbig="00010124 00321612"
  cllistabiobig="04321612"        # used for tasks validated with several procs only
fi

nam_path=$(echo ${REF_NAMDIR}/$cycle | sed -e 's/\//\\\//g' -e 's/\$/\\\$/g')
#
echo "\n **M_INFO   ** Chaining validation jobs for cycle $CYCLE \n" | tee -a ${LOG_MIT}
#
# profiling of the validation business
#
echo "\n **M_INFO   ** Profiling of the validation read from $PRO_FILE \n" | tee -a ${LOG_MIT}


#Main loop for reading lines of PROFILE file and creating appropriated scripts
#in the same order of the PROFILE file

cat ../${PRO_FILE} | sed "s/\t/ /g" |
while read VAR1 VAR2 VAR3
do
  echo "               *-->$VAR1<-->$VAR2<-->$VAR3<--*" | tee -a ${LOG_MIT}
  if [ -n "$VAR3" ] ; then
   # backslash slashes and dollars if present in the MYOWNBIN
   VAR3=$(echo $VAR3 | sed -e 's/\//\\\//g' -e 's/\$/\\\$/g')
  fi

  CODE_JOB=$VAR1
  GL_EGCO=$VAR2 
  UL_MOWN=$VAR3

# ===== LAM model light validation (small files) =====================================================================

#
# 2.AH1E hydrostatic adiabatic E001 with eulerian advection scheme
#
if [ "$CODE_JOB" = 'ah1e' ] ; then
 for extension in std vercor ; do
   strExtension=`echo "" | awk 'BEGIN {TLab["std"]="Thin-layer";TLab["vercor"]="Deep-layer";} { print TLab["'$extension'"];}'`
   set_job jobl_ah1e_e001_eul AH1E "Conf 001HYD euler; DFI; ${strExtension}" "$cllistab" 'Conf 001 euler'
 done
fi

#
# 2.AH1S hydrostatic adiabatic E001 with semi-lagrangian 3 time-level advection
#
if [ "$CODE_JOB" = 'ah1s' ] ; then
 for extension in std vercor vfe slhd ; do
   strExtension=`echo "" | awk 'BEGIN {TLab["std"]="Thin-layer; FD; no SLHD";TLab["vercor"]="Deep-layer; FD; no SLHD";TLab["vfe"]="Thin-layer; VFE; no SLHD";TLab["slhd"]="Thin-layer; FD; SLHD";} { print TLab["'$extension'"];}'`
   set_job jobl_ah1s_e001_sl3 AH1S "Conf 001HYD sl3tl; DFI; ${strExtension}" "$cllistab" 'Conf 001 3tlsl'
 done
fi

#
# 2.AH1T hydrostatic adiabatic E001 with semi-lagrangian 2 time-level advection
#
if [ "$CODE_JOB" = 'ah1t' ] ; then
 for extension in std vercor vfe slhd ; do
   strExtension=`echo "" | awk 'BEGIN {TLab["std"]="Thin-layer; FD; no SLHD";TLab["vercor"]="Deep-layer; FD; no SLHD";TLab["vfe"]="Thin-layer; VFE; no SLHD";TLab["slhd"]="Thin-layer; FD; SLHD";} { print TLab["'$extension'"];}'`
   set_job jobl_ah1t_e001_sl2 AH1T "Conf 001HYD sl2tl; DFI; ${strExtension}" "$cllistab" 'Conf 001 2tlsl'
 done
fi

#
# 2.AH5E hydrostatic adiabatic E501 with Eulerian advection scheme
#
if [ "$CODE_JOB" = 'ah5e' ] ; then
 set_job jobl_ah5e_e501_eul AH5E "Conf 501HYD euler; no DFI; FD; no SLHD" "$cllistab" 'test TL'
fi

#
# 2.AH5T hydrostatic adiabatic E501 with 2TL SL advection scheme
#
if [ "$CODE_JOB" = 'ah5t' ] ; then
 for extension in std vfe ; do
   strExtension=`echo "" | awk 'BEGIN {TLab["std"]="FD; no SLHD";TLab["vfe"]="VFE; no SLHD";} { print TLab["'$extension'"];}'`
   set_job jobl_ah5t_e501_sl2 AH5T "Conf 501HYD sl2tl; no DFI; ${strExtension}" "$cllistab" 'test TL'
 done
fi

#
# 2.AH4E hydrostatic adiabatic E401 with Eulerian advection scheme
#
if [ "$CODE_JOB" = 'ah4e' ] ; then
 set_job jobl_ah4e_e401_eul AH4E "Conf 401HYD euler; no DFI; FD; no SLHD" "$cllistab" 'test AD'
fi

#
# 2.AH4T hydrostatic adiabatic E401 with 2TL SL advection scheme
#
if [ "$CODE_JOB" = 'ah4t' ] ; then
 for extension in std vfe ; do
   strExtension=`echo "" | awk 'BEGIN {TLab["std"]="FD; no SLHD";TLab["vfe"]="VFE; no SLHD";} { print TLab["'$extension'"];}'`
   set_job jobl_ah4t_e401_sl2 AH4T "Conf 401HYD sl2tl; no DFI; ${strExtension}" "$cllistab" 'test TL'
 done
fi

#
# 2.AH6E hydrostatic with Buizza physics E601 with Eulerian advection scheme
#
if [ "$CODE_JOB" = 'ah6e' ] ; then
 set_job jobl_ah6e_e601_eul_physb AH6E "Conf 601HYD euler; no DFI; FD; no SLHD" "$cllistab" 'first SV computation'
fi

#
# 2.AH6T hydrostatic with Buizza physics E601 with SL2TL advection scheme
#
if [ "$CODE_JOB" = 'ah6t' ] ; then
 for extension in std vfe ; do
   strExtension=`echo "" | awk 'BEGIN {TLab["std"]="FD; no SLHD";TLab["vfe"]="VFE; no SLHD";} { print TLab["'$extension'"];}'`
   set_job jobl_ah6t_e601_sl2_physb AH6T "Conf 601HYD sl2tl; no DFI; ${strExtension}" "$cllistab" 'first SV computation'
 done
fi

#
# 2.AN1E non-hydrostatic adiabatic E001 with eulerian advection scheme
#
if [ "$CODE_JOB" = 'an1e' ] ; then
 for extension in std dlr ; do
   strExtension=`echo "" | awk 'BEGIN {TLab["std"]="Thin-layer";TLab["dlr"]="Deep-layer";} { print TLab["'$extension'"];}'`
   set_job jobl_an1e_e001_nhsad_d4_eul AN1E "Conf 001NH euler; DFI; ${strExtension}; FullPCiter; d4" "$cllistab" 'Conf 001 nh3dm d4 eul'
 done
fi

#
# 2.AN1S non-hydrostatic adiabatic E001 with semi-lagrangian 3 time-level advection
#
if [ "$CODE_JOB" = 'an1s' ] ; then
 for extension in std rdbbc dlr dlr_rdbbc ; do
   strExtension=`echo "" | awk 'BEGIN {TLab["std"]="Thin-layer; NoPCiter; d4";TLab["rdbbc"]="Thin-layer; NoPCiter; d4; RDbbc";TLab["dlr"]="Deep-layer; NoPCiter; d4";TLab["dlr_rdbbc"]="Deep-layer; NoPCiter; d4; RDbbc";} { print TLab["'$extension'"];}'`
   set_job jobl_an1s_e001_nhsad_d4_sl3 AN1S "Conf 001NH sl3tl; DFI; ${strExtension}" "$cllistab" 'Conf 001 nh3dm d4 3tlsl'
 done
fi

#
# 2.AN1T non-hydrostatic adiabatic E001 with semi-lagrangian 2 time-level advection scheme and PC iteration
#
if [ "$CODE_JOB" = 'an1t' ] ; then
 for extension in settls std dlr_settls dlr rdbbc rdbbc_pcc rdbbc_s2 rdbbc_vfe dlr_rdbbc gwadv gwadv_pcc gwadv_s2 gwadv_vfe dlr_gwadv dlr_gwadv_vfe ; do
   strExtension=`echo "" | awk 'BEGIN { TLab["settls"]="Thin-layer; FullPCiter; d4; Settls; FD";\
					TLab["std"]="Thin-layer; FullPCiter; d4; Nesc; FD";\
					TLab["dlr_settls"]="Deep-layer; FullPCiter; d4; Settls; FD";\
					TLab["dlr"]="Deep-layer; FullPCiter; d4; Nesc; FD";\
					TLab["rdbbc"]="Thin-layer; FullPCiter; d4; Nesc; RDbbc; FD";\
					TLab["rdbbc_pcc"]="Thin-layer; CheapPCiter; d4; Nesc; RDbbc; FD";\
					TLab["rdbbc_s2"]="Thin-layer; FullPCiter; d4; Nesc; RDbbc; FD; ND4SYS=2";\
					TLab["rdbbc_vfe"]="Thin-layer; FullPCiter; d4; Nesc; RDbbc; VFE";\
					TLab["dlr_rdbbc"]="Deep-layer; FullPCiter; d4; Nesc; RDbbc; FD";\
					TLab["gwadv"]="Thin-layer; FullPCiter; d4; Nesc; GWadv; FD";\
					TLab["gwadv_pcc"]="Thin-layer; CheapPCiter; d4; Nesc; GWadv; FD; ND4SYS=2";\
					TLab["gwadv_s2"]="Thin-layer; FullPCiter; d4; Nesc; GWadv; FD; ND4SYS=2";\
					TLab["gwadv_vfe"]="Thin-layer; FullPCiter; d4; Nesc; GWadv; VFE";\
					TLab["dlr_gwadv"]="Deep-layer; FullPCiter; d4; Nesc; GWadv; FD";\
					TLab["dlr_gwadv_vfe"]="Deep-layer; FullPCiter; d4; Nesc; GWadv; VFE";\
			  } { print TLab["'$extension'"];}'`
   set_job jobl_an1t_e001_nhsad_d4_sl2 AN1T "Conf 001NH sl2tl; DFI; ${strExtension}" "$cllistab" 'Conf 001 nh3dm d4 2tlsl pc'
 done
fi

#
# 2.AHUT Hydrostatic 1D model with 2 time-level semi-lagrangian advection scheme. ARPEGE-ALADIN physics
#        1 proc only
#
if [ "$CODE_JOB" = 'ahut' -a "$CLOPTIONDM" = 'mono' ] ; then
 set_job jobl_ahut_e001_sl2 AHUT "Conf 001HYD-1D sl2tl with ARPEGE/ALADIN physics" "$cllist1" '1dm with ARPEGE-ALADIN physics 2tlsl'
fi

#
# 2.ARUT Hydrostatic 1D model with 2 time-level semi-lagrangian advection scheme. AROME physics
#        1 proc only 
#
if [ "$CODE_JOB" = 'arut' -a "$CLOPTIONDM" = 'mono' ] ; then
 set_job jobl_arut_e001_sl2 ARUT "Conf 001HYD-1D sl2tl with AROME physics" "$cllist1" '1dm with AROME physics 2tlsl'
fi

#
# 2.AH2S Hydrostatic 2D model with 3 time-level semi-lagrangian advection scheme
#        1 proc only
#
if [ "$CODE_JOB" = 'ah2s' -a "$CLOPTIONDM" = 'mono' ] ; then
 set_job jobl_ah2s_e001_2dm_sl3 AH2S "Conf 001HYD-2D sl3tl; DFI" "$cllist1" '2dm 3tlsl'
fi

#
# 2.AH2T Hydrostatic 2D model with 2 time-level semi-lagrangian advection scheme
#        1 proc only
#
if [ "$CODE_JOB" = 'ah2t' -a "$CLOPTIONDM" = 'mono' ] ; then
 set_job jobl_ah2t_e001_2dm_sl2 AH2T "Conf 001HYD-2D sl2tl; DFI" "$cllist1" '2dm 2tlsl'
fi

#
# 2.AN2S Non-hydrostatic 2D model with 3 time-level semi-lagrangian advection scheme
#        1 proc only
#
if [ "$CODE_JOB" = 'an2s' -a "$CLOPTIONDM" = 'mono' ] ; then
 set_job jobl_an2s_e001_nh2dm_d4_sl3 AN2S "Conf 001NH-2D sl3tl; no DFI; NoPCiter; d4" "$cllist1" 'nh2dm d4 3tlsl'
fi

#
# 2.AN2T Non-hydrostatic 2D model with 2 time-level semi-lagrangian advection scheme and PC iteration
#        1 proc only
#
if [ "$CODE_JOB" = 'an2t' -a "$CLOPTIONDM" = 'mono' ] ; then
 for extension in rdbbc_settls rdbbc gwadv ; do
   strExtension=`echo "" | awk 'BEGIN {TLab["rdbbc_settls"]="Settls; RDbbc";TLab["rdbbc"]="Nesc; RDbbc";TLab["gwadv"]="Nesc; GWadv";} { print TLab["'$extension'"];}'`
   set_job jobl_an2t_e001_nh2dm_d4_sl2 AN2T "Conf 001NH-2D sl2tl; DFI; FullPCiter; d4; ${strExtension}" "$cllist1" 'nh2dm d4 2tlsl pc'
 done
fi

# ===== LAM model light validation (fullpos) =====================================================================

#
# 2.AH9E  Hydrostatic E927 and EE927
#
#       - "jobl_ah9e_e927_fp_cou"      - coupling ARPEGE-ALADIN
#       - "jobl_ah9e_e927_fp_aru"      - coupling ARPEGE-AROME (upper air fields)
#       - "jobl_ah9e_ee927_fp_arunes"  - nesting AROME-AROME
#
if [ "$CODE_JOB" = 'ah9e' ] ; then
# - ARPEGE towards ALADIN
 set_job jobl_ah9e_e927_fp_cou AH9E "Conf 001HYD E927-NFPOS2 COU" "$cllistabbig" 'coupling ARPEGE-ALADIN'
#
# - ARPEGE towards AROME
 set_job jobl_ah9e_e927_fp_aru AH9E "Conf 001HYD E927-NFPOS2 ARU" "$cllistabbig" 'coupling ARPEGE-AROME'
#
# - AROME towards AROME
 set_job jobl_ah9e_ee927_fp_arunes AH9E "Conf 001HYD EE927-NFPOS2 ARUNES" "$cllistabbig" 'nesting AROME-AROME'
fi

#
# 2.AHFE  Full-POS tests:
#
#       - "jobl_ahfe_e001_fp_mod"    - basic ARPEGE fullpos CFPFMT='MODEL'
#       - "jobl_ahfe_e001_fp_gri1"   - basic ALADIN fullpos CFPFMT='LELAM', subgrid without E-zone
#       - "jobl_ahfe_e001_fp_gri2"   - basic ALADIN fullpos CFPFMT='LELAM', native grid without E-zone
#       - "jobl_ahfe_e001_fp_lal"    - basic ALADIN fullpos CFPFMT='LALON'
#       - "jobl_ahfe_e001_fp_lam1"   - basic ALADIN fullpos CFPFMT='LELAM' with E-zone
#       - "jobl_ahfe_e001_fp_lam2"   - basic ARPEGE fullpos CFPFMT='LELAM' with E-zone
#       - "jobl_ahfe_e001_fp_ope2"   - operational fullpos, CFPFMT='LALON'
#       - "jobl_ahfe_e001_fp_opex"   - export-like fullpos CFPFMT='LELAM' (extraction of C+I)
#       - "jobl_ahfe_e001_inl"       - basic fullpos in-line
#        
#
if [ "$CODE_JOB" = 'ahfe' ] ; then
 set_job jobl_ahfe_e001_fp_mod AHFE "Conf 001HYD FPOS MOD; LELAM=T; CFPFMT=MODEL; OFF-LINE" "$cllistabbig" 'fullpos model'
 set_job jobl_ahfe_e001_fp_gri1 AHFE "Conf 001HYD FPOS GRI1; LELAM=T; CFPFMT=LELAM; C+I; OFF-LINE" "$cllistabbig" 'fullpos subgrid'
 set_job jobl_ahfe_e001_fp_gri2 AHFE "Conf 001HYD FPOS GRI2; LELAM=T; CFPFMT=LELAM; C+I; OFF-LINE" "$cllistabbig" 'fullpos extract'
 set_job jobl_ahfe_e001_fp_lal AHFE "Conf 001HYD FPOS LAL; LELAM=T; CFPFMT=LALON; OFF-LINE" "$cllistabbig" 'fullpos lalon'
 set_job jobl_ahfe_e001_fp_lam1 AHFE "Conf 001HYD FPOS LAM1; LELAM=T; CFPFMT=LELAM; C+I+E; OFF-LINE" "$cllistabbig" 'ALADIN fullpos + E zone'
 set_job jobl_ahfe_e001_fp_lam2 AHFE "Conf 001HYD FPOS LAM2=E927; LELAM=F; CFPFMT=LELAM; C+I+E; OFF-LINE" "$cllistab" 'ARPEGE fullpos + E zone'
 set_job jobl_ahfe_e001_fp_ope2 AHFE "Conf 001HYD FPOS OPE2; LELAM=T; CFPFMT=LALON; OFF-LINE" "$cllistabbig" 'operational fullpos'
 set_job jobl_ahfe_e001_fp_opex AHFE "Conf 001HYD FPOS OPEX; LELAM=T; CFPFMT=LELAM; C+I; OFF-LINE" "$cllistabbig" 'export-like fullpos'
 set_job jobl_ahfe_e001_inl AHFE "Conf 001HYD FPOS INL; LELAM=T; CFPFMT=MODEL; IN-LINE" "$cllistabbig" 'fullpos in-line'
fi

#
# 2.AHME  Full-POS tests to make SURFEX surface fields:
#
#       - "jobl_ahme_e001_fp_lamars" - ARPEGE fullpos CFPFMT='LELAM' with E-zone doing AROME surface fields
#        
#
if [ "$CODE_JOB" = 'ahme' -a "$CLOPTIONDM" = 'mono' ] ; then
 set_job jobl_ahme_e001_fp_lamars AHME "Conf 001HYD FPOS LAMARS; LELAM=F; CFPFMT=LELAM; C+I+E; OFF-LINE" "$cllist1" 'ARPEGE fullpos + E zone'
fi

# ===== LAM model complementary validation ===================================================================================

#
# 2.AGIT Testing Incrimental DFI with SL2TL advection scheme
#
if [ "$CODE_JOB" = 'agit' ] ; then
 set_job jobl_agit_e001_idfi AGIT "Conf 001HYD sl2tl (IDFI test); DFI" "$cllistabbig" 'IDFI test'
fi

#
# 2.AG1T hydrostatic oper-type of E001 (2TLSL+oper physics+B-level)
#
if [ "$CODE_JOB" = 'ag1t' ] ; then
 set_job jobl_ag1t_e001_fr_oper AG1T "Conf 001HYD sl2tl (cf. oper); DFI" "$cllistabbig" 'Conf 001 oper B-lev; DFI'
fi

#
# 2.AA1T hydrostatic LACE-ALARO-type of E001 (2TLSL+ALARO physics+B-level)
#
if [ "$CODE_JOB" = 'aa1t' ] ; then
 for extension in old ; do ## possible choices: old, mix, std
   set_job jobl_aa1t_e001_lacealaro AA1T "Conf 001HYD sl2tl (cf. ALARO); DFI" "$cllistabbig" 'Conf 001 LACE-ALARO B-lev; DFI'
 done
fi

#
# 2.AC1T hydrostatic rotated Mercator GRANLMRT domain E001 (12 hour+2TLSL+oper physics+B-level)
#
if [ "$CODE_JOB" = 'ac1t' ] ; then
 set_job jobl_ac1t_e001_sl2 AC1T "Conf 001HYD sl2tl (rot. Mercator GRANLMRT); DFI" "$cllistabbig" 'Conf 001 rotated Mercator domain GRANLMRT 12h B-lev'
fi

#
# 2.AC1U non-hydrostatic rotated Mercator GRANLMRT domain E001 (12 hour+2TLSL+oper physics+B-level)
#
if [ "$CODE_JOB" = 'ac1u' ] ; then
 set_job jobl_ac1u_e001_nh_sl2 AC1U "Conf 001NH sl2tl (rot. Mercator GRANLMRT); DFI" "$cllistabbig" 'Conf 001 NH rotated Mercator GRANLMRT domain 12h B-lev; DFI'
fi

#
# 2.AR1T NH and HYD AROME E001 with physics
#
if [ "$CODE_JOB" = 'ar1t' ] ; then
 for extension in std pc pcc hyd ; do
   strExtension=`echo "" | awk 'BEGIN {TLab["std"]="NoPCiter; NH d4; Settls; RDbbc";TLab["pc"]="FullPCiter; NH d4; Nesc; GWadv; nd4sys=2";TLab["pcc"]="CheapPCiter; NH d4; Nesc; GWadv; nd4sys=2";TLab["hyd"]="NoPCiter; hydrostatic; Settls";} { print TLab["'$extension'"];}'`
   set_job jobl_ar1t_e001_oper AR1T "Conf 001 sl2tl (cf. AROME); no DFI; ${strExtension}" "$cllistabbig" 'Conf 001 AROME B-lev; no DFI'
 done
fi
if [ "$CODE_JOB" = 'ar1t' -a "$CLOPTIONDM" = 'multi' ] ; then
 for extension in pccios ; do
   strExtension=`echo "" | awk 'BEGIN {TLab["pccios"]="CheapPCiter; NH d4; Nesc; GWadv; nd4sys=2; io_server";} { print TLab["'$extension'"];}'`
   set_job jobl_ar1t_e001_oper AR1T "Conf 001 sl2tl (cf. AROME); no DFI; ${strExtension}" "$cllistabiobig" 'Conf 001 AROME B-lev; no DFI'
 done
fi

#
# 2.AXCX e923 / clim files preparation
#
if [ "$CODE_JOB" = 'axcx' -a "$CLOPTIONDM" = 'mono' ] ; then
 for domaine in lelam_lace lelam_france lelam_reunion lalon_franx01 ; do
   set_job jobl_axcx_e923 AXCX "Conf 923; domain=${domaine}" "$cllist1" 'test e923'
 done # domaine
fi

#
# 2.AXSY makepgd / make PGD file for AROME.
#
if [ "$CODE_JOB" = 'axsy' -a "$CLOPTIONDM" = 'mono' ] ; then
 set_job jobl_axsy_makepgd AXSY "make PGD file for AROME" "$cllist1" 'test make PGD file for AROME'
fi

# ===== LAM model additional optional scripts ===================================================================================

#
# 2.AS1T NH AROME E001
#
if [ "$CODE_JOB" = 'as1t' ] ; then
 for extension in sl2 sl2_adiab sl2_hyd sl3 ; do
   strExtension=`echo "" | awk 'BEGIN {TLab["sl2"]="sl2tl; d4; Settls; RDbbc";TLab["sl2_adiab"]="sl2tl adiab; d4; Settls; RDbbc";TLab["sl2_hyd"]="sl2tl; Settls";TLab["sl3"]="sl3tl; d4; Settls; RDbbc";} { print TLab["'$extension'"];}'`
   set_job jobl_as1t_e001_oper AS1T "Conf 001NH (cf. AROME large dom); no DFI; NoPCiter; ${strExtension}" "$cllistabbig" 'Conf 001 AROME large dom B-lev; no DFI' 
 done
fi

#
# 2.AI1T hydrostatic HIRLAM-type of E001 (2TLSL+HIRLAM physics+B-level)
#
if [ "$CODE_JOB" = 'ai1t' ] ; then
 for extension in std ; do ## possible choices: ???
   set_job jobl_ai1t_e001_hl AI1T "Conf 001HYD sl2tl (cf. HIRLAM); DFI" "$cllistabbig" 'Conf 001 HIRLAM B-lev; DFI'
 done
fi

# ===== Global model light validation ECO ============================================================================

#
# 2.AHEA/ hydrostatic eulerian adiabatic configuration 001
#
if [ "$CODE_JOB" = 'ahea' ] ; then
 set_job jobg_ahea AHEA 'Conf 001HYD euler adiab TL031L15c1; no DFI' "$cllistab" 'Conf 001 eul adiab'
fi

#
# 2.AHSA/ hydrostatic SL3TL semi-lagrangian adiabatic configuration 001
#
if [ "$CODE_JOB" = 'ahsa' ] ; then
 set_job jobg_ahsa AHSA 'Conf 001HYD sl3tl adiab TL031L15c1; no DFI' "$cllistab" 'Conf 001 3tlsl adiab'
fi

#
# 2.AHLA/ hydrostatic SL2TL semi-lagrangian adiabatic configuration 001
#
if [ "$CODE_JOB" = 'ahla' ] ; then
 set_job jobg_ahla AHLA 'Conf 001HYD sl2tl adiab TL031L15c1; no DFI' "$cllistab" 'Conf 001 2tlsl adiab'
fi

#
# 2.MHEA/ hydrostatic eulerian diabatic configuration 001
#
if [ "$CODE_JOB" = 'mhea' ] ; then
 set_job jobg_mhea MHEA 'Conf 001HYD euler TL031L15c1; no DFI' "$cllistab" 'Conf 001 eul'
fi

#
# 2.MHSA/ hydrostatic SL3TL semi-lagrangian diabatic configuration 001
#
if [ "$CODE_JOB" = 'mhsa' ] ; then
 set_job jobg_mhsa MHSA 'Conf 001HYD sl3tl TL031L15c1; no DFI' "$cllistab" 'Conf 001 3tlsl'
fi

#
# 2.MHLA/ hydrostatic SL2TL semi-lagrangian diabatic configuration 001
#
if [ "$CODE_JOB" = 'mhla' ] ; then
 set_job jobg_mhla MHLA 'Conf 001HYD sl2tl TL031L15c1; no DFI' "$cllistab" 'Conf 001 2tlsl'
fi

#
# 2.AHEH/ hydrostatic eulerian adiabatic configuration 001 (stretched-tilted)
#
if [ "$CODE_JOB" = 'aheh' ] ; then
 set_job jobg_aheh AHEH 'Conf 001HYD euler adiab TL030L15c2.4; DFI' "$cllistab" 'Conf 001 eul adiab'
fi

#
# 2.AHSH/ hydrostatic SL3TL semi-Lagrangian adiabatic configuration 001 (stretched-tilted)
#
if [ "$CODE_JOB" = 'ahsh' ] ; then
 set_job jobg_ahsh AHSH 'Conf 001HYD sl3tl adiab TL030L15c2.4; DFI' "$cllistab" 'Conf 001 3tlsl adiab'
fi

#
# 2.AHLH/ hydrostatic SL2TL semi-Lagrangian adiabatic configuration 001 (stretched-tilted)
#
if [ "$CODE_JOB" = 'ahlh' ] ; then
 set_job jobg_ahlh AHLH 'Conf 001HYD sl2tl adiab TL030L15c2.4; DFI' "$cllistab" 'Conf 001 2tlsl adiab'
fi

#
# 2.MHEH/ hydrostatic eulerian diabatic configuration 001 (stretched-tilted)
#
if [ "$CODE_JOB" = 'mheh' ] ; then
 set_job jobg_mheh MHEH 'Conf 001HYD euler TL030L15c2.4; DFI' "$cllistab" 'Conf 001 eul'
fi

#
# 2.MHSH/ hydrostatic SL3TL semi-Lagrangian diabatic configuration 001 (stretched-tilted)
#
if [ "$CODE_JOB" = 'mhsh' ] ; then
 set_job jobg_mhsh MHSH 'Conf 001HYD sl3tl TL030L15c2.4; DFI' "$cllistab" 'Conf 001 3tlsl'
fi

#
# 2.MHLH/ hydrostatic SL2TL semi-Lagrangian diabatic configuration 001 (stretched-tilted)
#
if [ "$CODE_JOB" = 'mhlh' ] ; then
 set_job jobg_mhlh MHLH 'Conf 001HYD sl2tl TL030L15c2.4; DFI' "$cllistab" 'Conf 001 2tlsl'
fi

#
# 2.ANEY/ non-hydrostatic eulerian adiabatic configuration 001 (stretched-tilted)
#
if [ "$CODE_JOB" = 'aney' ] ; then
 set_job jobg_aney ANEY 'Conf 001NH euler adiab TL030L15c2.4; DFI' "$cllistab" 'Conf 001 NH eul adiab'
fi

#
# 2.ANSY/ non-hydrostatic SL3TL semi-Lagrangian adiabatic configuration 001 (stretched-tilted)
#
if [ "$CODE_JOB" = 'ansy' ] ; then
 set_job jobg_ansy ANSY 'Conf 001NH sl3tl adiab TL030L15c2.4; DFI' "$cllistab" 'Conf 001 NH 3tlsl adiab'
fi

#
# 2.ANLY/ non-hydrostatic SL2TL semi-Lagrangian adiabatic configuration 001 (stretched-tilted)
#
if [ "$CODE_JOB" = 'anly' ] ; then
 set_job jobg_anly ANLY 'Conf 001NH sl2tl adiab TL030L15c2.4; DFI' "$cllistab" 'Conf 001 NH 2tlsl'
fi

#
# 2.MNEY/ non-hydrostatic eulerian diabatic configuration 001 (stretched-tilted)
#
if [ "$CODE_JOB" = 'mney' ] ; then
 set_job jobg_mney MNEY 'Conf 001NH euler TL030L15c2.4; DFI' "$cllistab" 'Conf 001 NH eul'
fi

#
# 2.MNSY/ non-hydrostatic SL3TL semi-Lagrangian diabatic configuration 001 (stretched-tilted)
#
if [ "$CODE_JOB" = 'mnsy' ] ; then
 set_job jobg_mnsy MNSY 'Conf 001NH sl3tl TL030L15c2.4; DFI' "$cllistab" 'Conf 001 NH 3tlsl'
fi

#
# 2.MNLY/ non-hydrostatic SL2TL semi-Lagrangian diabatic configuration 001 (stretched-tilted)
#
if [ "$CODE_JOB" = 'mnly' ] ; then
 set_job jobg_mnly MNLY 'Conf 001NH sl2tl TL030L15c2.4; DFI' "$cllistab" 'Conf 001 NH 2tlsl'
fi

#
# 2.5HEY/ hydrostatic eulerian adiabatic configuration 501
#
if [ "$CODE_JOB" = '5hey' ] ; then
 set_job jobg_5hey 5HEY 'Conf 501HYD euler adiab TL031L15c1 and TL030L15c2.4; FD; no DFI' "$cllistab" 'Conf 501 eul adiab'
fi

#
# 2.5HLY/ hydrostatic SL2TL semi-lagrangian adiabatic configuration 501
#
if [ "$CODE_JOB" = '5hly' ] ; then
 set_job jobg_5hly 5HLY 'Conf 501HYD sl2tl adiab TL031L15c1 and TL030L15c2.4; VFE; no DFI' "$cllistab" 'Conf 501 2tlsl adiab'
fi

#
# 2.5HLZ/ hydrostatic SL2TL semi-lagrangian adiabatic configuration 501 (SLHD)
#
if [ "$CODE_JOB" = '5hlz' ] ; then
 set_job jobg_5hlz 5HLZ 'Conf 501HYD sl2tl adiab TL031L15c1 and TL030L15c2.4; VFE; SLHD; no DFI' "$cllistab" 'Conf 501 2tlsl adiab slhd'
fi

#
# 2.4HEY/ hydrostatic eulerian adiabatic configuration 401
#
if [ "$CODE_JOB" = '4hey' ] ; then
 set_job jobg_4hey 4HEY 'Conf 401HYD euler adiab TL031L15c1 and TL030L15c2.4; FD; no DFI' "$cllistab" 'Conf 401 eul adiab'
fi

#
# 2.4HLY hydrostatic SL2TL semi-lagrangian adiabatic configuration 401
#
if [ "$CODE_JOB" = '4hly' ] ; then
 set_job jobg_4hly 4HLY 'Conf 401HYD sl2tl adiab TL031L15c1 and TL030L15c2.4; VFE; no DFI' "$cllistab" 'Conf 401 2tlsl adiab'
fi

#
# 2.4HLZ hydrostatic SL2TL semi-lagrangian adiabatic configuration 401 (SLHD)
#
if [ "$CODE_JOB" = '4hlz' ] ; then
 set_job jobg_4hlz 4HLZ 'Conf 401HYD sl2tl adiab TL031L15c1 and TL030L15c2.4; VFE; SLHD; no DFI' "$cllistab" 'Conf 401 2tlsl adiab slhd'
fi

#
# 2.6HEX/ hydrostatic eulerian configuration 601
#
if [ "$CODE_JOB" = '6hex' ] ; then
 set_job jobg_6hex 6HEX 'Conf 601HYD euler TL031L15c1; FD; no DFI' "$cllistab" 'Conf 601 eul'
fi

#
# 2.6HLX/ hydrostatic SL2TL semi-Lagrangian configuration 601
#
if [ "$CODE_JOB" = '6hlx' ] ; then
 set_job jobg_6hlx 6HLX 'Conf 601HYD sl2tl TL031L15c1; VFE; no DFI' "$cllistab" 'Conf 601 2tlsl'
fi

# ===== Global model light validation ================================================================================

#
# 2.5HEX/ hydrostatic eulerian diabatic configuration 501 (stretched-tilted): simplified physics
#
if [ "$CODE_JOB" = '5hex' ] ; then
 set_job jobg_5hex 5HEX 'Conf 501HYD euler TL107L70c1; FD; no DFI' "$cllistabbig" 'Conf 501 eul phys'
fi

#
# 2.5HLX/ hydrostatic SL2TL semi-lagrangian diabatic configuration 501 (stretched-tilted): simplified physics
#
if [ "$CODE_JOB" = '5hlx' ] ; then
 set_job jobg_5hlx 5HLX 'Conf 501HYD sl2tl TL107L70c1; VFE; no DFI' "$cllistabbig" 'Conf 501 2tlsl phys'
fi

#
# 2.4HEX/ hydrostatic eulerian diabatic configuration 401 (stretched-tilted): simplified physics
#
if [ "$CODE_JOB" = '4hex' ] ; then
 set_job jobg_4hex 4HEX 'Conf 401HYD euler TL107L70c1; FD; no DFI' "$cllistabbig" 'Conf 401 eul phys'
fi

#
# 2.4HLX/ hydrostatic SL2TL semi-lagrangian diabatic configuration 401 (stretched-tilted): simplified physics
#
if [ "$CODE_JOB" = '4hlx' ] ; then
 set_job jobg_4hlx 4HLX 'Conf 401HYD sl2tl TL107L70c1; VFE; no DFI' "$cllistabbig" 'Conf 401 2tlsl phys'
fi

#
# 2.FPFA/ Off-line FULL-POS, type NFPOS2: departure: TL107c1; final: TL798c2.4.
#
if [ "$CODE_JOB" = 'fpfa' ] ; then
 set_job jobg_fpfa FPFA 'Conf 001HYD FPOS NFPOS2-L2H; CFPFMT=GAUSS; OFF-LINE' "$cllistabbig" 'Conf 001 fullpos l2h'
fi

#
# 2.FPFB/ Off-line FULL-POS, type NFPOS2: departure: TL798c2.4; final: TL107c1.
#
if [ "$CODE_JOB" = 'fpfb' ] ; then
 set_job jobg_fpfb FPFB 'Conf 001HYD FPOS NFPOS2-H2L; CFPFMT=GAUSS; OFF-LINE' "$cllistabbig" 'Conf 001 fullpos h2l'
fi

#
# 2.FPSA/ Off-line FULL-POS, "MODEL"
#
if [ "$CODE_JOB" = 'fpsa' ] ; then
 set_job jobg_fpsa FPSA 'Conf 001HYD FPOS; CFPFMT=MODEL; OFF-LINE' "$cllistabbig" 'Conf 001 fullpos model'
fi

#
# 2.FPGA/ Off-line FULL-POS, "GAUSS"
#
if [ "$CODE_JOB" = 'fpga' ] ; then
 set_job jobg_fpga FPGA 'Conf 001HYD FPOS; CFPFMT=GAUSS; OFF-LINE' "$cllistabbig" 'Conf 001 fullpos gauss'
fi

#
# 2.FPSU/ Transform files with a new set of vertical levels and test that these vertical levels can be used for LVFE_REGETA=T.
#
if [ "$CODE_JOB" = 'fpsu' ] ; then
 set_job jobg_fpsu FPSU 'Conf 001HYD FPOS; change set of levels; OFF-LINE' "$cllistab" 'Conf 001'
fi

#
# 2.FPSV/ Add NH variables or grid-point q on files.
#
if [ "$CODE_JOB" = 'fpsv' ] ; then
 # -- addnhvar --
 set_job jobg_fpsv_addnhvar FPSV 'Conf 001HYD FPOS; CFPFMT=MODEL; add NH variables; OFF-LINE' "$cllistabbig" 'Conf 001'
 # -- gpq --
 set_job jobg_fpsv_gpq FPSV 'Conf 001HYD FPO; CFPFMT=MODEL; add grid-point q; OFF-LINES' "$cllistabbig" 'Conf 001'
fi

#
# 2.FPLA/ Off-line FULL-POS, "LALON", cf. operational 5 domains FULL-POS
#
if [ "$CODE_JOB" = 'fpla' ] ; then
 set_job jobg_fpla FPLA 'Conf 001HYD FPOS 5 domains; CFPFMT=LALON; OFF-LINE' "$cllistabbig" 'Conf 001 fullpos'
fi

# ===== Global model complementary validation ================================================================================

#
# 2.FILA/ cf. FPLA but in-line.
#
if [ "$CODE_JOB" = 'fila' ] ; then
 set_job jobg_fila FILA 'Conf 001HYD FPOS 5 domains; CFPFMT=LALON; IN-LINE' "$cllistabbig" 'Conf 001 in-line fullpos'
fi

# 
# 2.FPLB/ Off-line FULL-POS, "LALON", cf. operational 5 domains FULL-POS but NH
#
if [ "$CODE_JOB" = 'fplb' ] ; then
 set_job jobg_fplb FPLB 'Conf 001NH FPOS 5 domains; CFPFMT=LALON; OFF-LINE' "$cllistabbig" 'Conf 001 NH fullpos'
fi

# 
# 2.FILB/ cf. FPLB but in-line.
#
if [ "$CODE_JOB" = 'filb' ] ; then
 set_job jobg_filb FILB 'Conf 001NH FPOS 5 domains; CFPFMT=LALON; IN-LINE' "$cllistabbig" 'Conf 001 NH in-line fullpos'
fi

#
# 2.MHLJ/ hydrostatic oper-type configuration 001 (2TLSL+oper physics)
#
if [ "$CODE_JOB" = 'mhlj' ] ; then
 for extension in std flt ; do
   set_job jobg_mhlj MHLJ "Conf 001HYD sl2tl TL798L70c2.4; DFI; LegTransf=${extension}" "$cllistabbig" 'Conf 001 oper'
 done
fi

#
# 2.MHLK/ hydrostatic oper-type configuration 001 (2TLSL+oper physics) with restart
#
if [ "$CODE_JOB" = 'mhlk' ] ; then
 set_job jobg_mhlk MHLK 'Conf 001HYD sl2tl TL798L70c2.4 with restart; DFI' "$cllistabbig" 'Conf 001 oper with restart'
fi

#
# 2.MHLI/ hydrostatic oper-type configuration 001 (2TLSL+oper physics) with io-server
#
if [ "$CODE_JOB" = 'mhli' -a "$CLOPTIONDM" = 'multi' ] ; then
 for extension in std ; do
   set_job jobg_mhli MHLI "Conf 001HYD sl2tl TL798L70c2.4; DFI; io_server; LegTransf=${extension}" "$cllistabiobig" 'Conf 001 oper with io_server'
 done
fi

#
# 2.C923/ configuration 923
#
if [ "$CODE_JOB" = 'c923' -a "$CLOPTIONDM" = 'mono' ] ; then
 set_job jobg_c923 C923 'Conf 923; domain=ARP METROPOLE ' "$cllist1" 'Conf 923'
fi

#
# 2.C901/ configuration 901
#
if [ "$CODE_JOB" = 'c901' -a "$CLOPTIONDM" = 'mono' ] ; then
 set_job jobg_c901 C901 'Conf 901' "$cllist1" 'Conf 901'
fi

#
# 2.DILA/ configuration 911
#
if [ "$CODE_JOB" = 'dila' ] ; then
 set_job jobg_dila DILA 'Conf 911' "$cllistab" 'Conf 911'
fi

#
# 2.RGRI/ make reduced Gaussian grids via RGRID
#
if [ "$CODE_JOB" = 'rgri' ] ; then
 set_job jobg_rgri RGRI 'Make reduced Gaussian grids' "$cllistab" 'Make reduced Gaussian grids' 
fi

#
# 2.FPMB/ Off-line FULL-POS, "LALON": makes filtering matrices (no input file nor input climatology read).
#
if [ "$CODE_JOB" = 'fpmb' ] ; then
 set_job jobg_fpmb FPMB 'Conf 001 FPOS (makes filtering matrices; input RD matrices); CFPFMT=LALON; OFF-LINE' "$cllistabbig" 'Conf 001 fullpos (makes filtering matrices; input RD matrices)'
fi

#
# 2.FPMC/ Off-line FULL-POS, "LALON": makes filtering matrices (no input file nor input climatology read, no input MATDILA/CONT read).
#
if [ "$CODE_JOB" = 'fpmc' ] ; then
 set_job jobg_fpmc FPMC 'Conf 001 FPOS (makes filtering matrices; no input RD matrices); CFPFMT=LALON; OFF-LINE' "$cllistabbig" 'Conf 001 fullpos (makes filtering matrices; no input RD matrices)'
fi


#End of Main loop 
done

#---------------------------------------------------------------------------------------------------------
# 3. Launch - Start the chain of job submissions
#---------------------------------------------------------------------------------------------------------

# provisional end of chain
#
# launch first job of the chain
#
cd $JOB_DIR
echo "\n **M_INFO   ** Submit chainjob rank 0 \n" | tee -a ${LOG_MIT}

##neu $SUBMIT chainjob_000
cd $LOCAL_DIR
echo "\n **M_INFO   ** Create rank_last.x${MITRA_PID} with $seqn \n" | tee -a ${LOG_MIT}
echo $(( $seqn -1 )) > rank_last.x${MITRA_PID}
echo "\n **************************************************" | tee -a ${LOG_MIT}
echo " **M_INFO   ** END OF mitraillette.x ( id = ${MITRA_PID} )" | tee -a ${LOG_MIT}
echo " **************************************************\n" | tee -a ${LOG_MIT}

echo You can start the mitraillette chain by running test.x${MITRA_PID}
exit 0
