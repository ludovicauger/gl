#!/bin/ksh
#

#=============================================================================
#|            PORTABLE MITRAILLETTE. VERSION February 2017                   |
#|            May be used for cycles CY44                                    |
#=============================================================================

#************************************************************************************************************************
# LA MITRAILLETTE                                                                                                       #
#                                                                                                                       #
#  C. Fischer *Meteo-France/CNRM/GMAP*                                                                                  #
#   original du 18 juin 1999                                                                                            #
#   march 2004 revision (A. Dziedzic, add some configurations)                                                          #
#   december 2004 revision (K. Yessad, possibility to choose monoproc or multiproc jobs)                                #
#   january 2005 revision (K. Yessad, remove obsolete configs, add new configs)                                         #
#   march 2005 revision (K. Yessad, add new configs)                                                                    #
#   june 2005 revision (M. Janousek + M. Jerczynski, various improvements, add new configs)                             #
#   december 2006 revision (G. Boloni, add new configs)                                                                 #
#   february 2007 revision (K. Yessad + P. Saez, remove obsolete configs, add new configs, upgrades)                    #
#   april 2007 revision (author=???, add new configs)                                                                   #
#   april 2008 revision (Tomas Wilhelmsson, made portable to ECMWF HPCE)                                                #
#   august 2008 revision (author=???, new NH configs)                                                                   #
#   october 2008 revision (Ulf Andrae, (re)port to ECMWF HPCE / SMHI Linux cluster)                                     #
#   january 2009 revision (P. Saez, upgrades)                                                                           #
#   spring 2010 complete revision                                                                                       #
#   spring 2011 complete revision                                                                                       #
#   september 2011 revision (physics cy36t1_op2)                                                                        #
#   december 2011 revision (add AC1T, AC1U, AXSX, AXSY)                                                                 #
#   june 2012 revision                                                                                                  #
#   april 2013 revision                                                                                                 #
#   summer 2013 revisions (porting on BULL)                                                                             #
#   january 2014 revision (removal of command line)                                                                     #
#   april 2014 revision (merge mitrarp/mitraillette environments)                                                       #
#   december 2014 revision (v122014)                                                                                    #
#   march 2015 revision (v032015)                                                                                       #
#   january 2016 revision (v012016)                                                                                     #
#   july 2016 revision (v072016)                                                                                        #
#   february 2017 revision (v022017; new flexible MITRAILLETTE)                                                         #
#*****************                                                                                                      #
#                                                                                                                       #
#  Usage :  mitraillette.x CYCLE PRO_FILE 
#           mitraillette.x ?                                                                                            #
#                                                                                                                       #
#  Localisation        : [machine] ~yessad/mitraille/mitraillette.x                                                     #
#                        Under GIT: mitraille/procedures/mitraillette.x                                                 #
#                                                                                                                       #
#*****************                                                                                                      #
#  Script used to test a list of ARPEGE, ALADIN, AROME, ALARO configurations.                                           #
#  This script uses job chaining; when a job ends, it automatically sends the following job.                            #
#  "mitraillette" starts sequence itself, then each job launches script "test.x${MITRA_PID}" which                      #
#   allows to chain "qsub" in the appropriate directory (matching with cycle to be validated).                          #
#  "mitraillette" fills files "rank_file.x${MITRA_PID}" and "rank_last.x${MITRA_PID}"; it reads                         #
#   configurations to be validated in a file named PRO_FILE.                                                            #
#  Finally, "mitraillette" provides a file named "log_file_$CYCLE_${MITRA_PID}" under directory "$MITRA_HOME":          #
#   this file provided the set of configurations asked for in tests with their order number.                            #
#                                                                                                                       #
#---------------------------------------------------------------------------                                            #
#  User must do the non-automatic following actions:                                                                    #
#   * create file PRO_FILE.                                                                                             #
#   * execute "mitraillette.x CYCLE PRO_FILE"                                                                           #
#     CYCLE name should be in capital letters and should match the directory [cycle]                                    #
#     (in lowercase letters, under "$MITRA_HOME") where jobs are stored.                                                #
#                                                                                                                       #
#---------------------------------------------------------------------------                                            #
#  Where are stored input data and environnement files?                                                                 #
#---------------------------------------------------------------------------                                            #
#                                                                                                                       #
#  * Each task is now described by an identifier starting for example by GM, GE, L3, L2, L1.                            #
#    GM: global model, LECMWF=F                                                                                         #
#    GE: global model, LECMWF=T                                                                                         #
#    L3: LAM model (3D)                                                                                                 #
#    L2: 2D LAM model                                                                                                   #
#    L1: 1D LAM model (column)                                                                                          #
#    This identifier is used at several places, for example in protojobs and namelists.                                 #
#    This identifier tries to describe what does the job.                                                               #
#                                                                                                                       #
#----------------------------------------                                                                               #
#  * Input files are stored on: ~yessad/anal_mitraille/                                                                 #
#                                                                                                                       #
#  * Namelists : ~yessad/mitraille/namelist/[cycle]                                                                     #
#    Under GIT: directory mitraille/namelist                                                                            #
#    A new directory must be created for namelists at each new cycle.                                                   #
#    Namelists may contain some character chains which can be substituted by scripts.                                   #
#    Namelists names are generally [identifier].nam                                                                     #
#                                                                                                                       #
#  * Protojobs scripts : ~yessad/mitraille/protojobs_[VERSIONMIT]                                                       #
#    Under GIT: directory mitraille/protojobs                                                                           #
#    Protojobs names are generally [identifier].pjob                                                                    #
#                                                                                                                       #
#  * Chainjob files have a name [identifier].cjob                                                                       #
#                                                                                                                       #
#  * Output files have a name starting by O[identifier]                                                                 #
#----------------------------------------                                                                               #
#  Former four character codes (ex AH1E, AN1E, MHLJ) will progessively disappear.                                       #
#                                                                                                                       #
#************************************************************************************************************************



# Specifiy and store the current directory
MITRA_HOME=`pwd`
echo MITRA_HOME=$MITRA_HOME > mitra_home_location
MTR_LOC_FILE=$MITRA_HOME/mitra_home_location

# Host specific settings

# Rename any digits in hostname (translating "hpce0105" to "hpce")
## HOST=`uname -n | tr -d "[:digit:]"`
HOST=$STATION

# Copy arguments

CYCLE=$1
PRO_FILE=$2

# Which MITRAILLETTE version?
VERSIONMIT=v022017

# Get the configuration
. ${HOME}/mitraille/protojobs_${VERSIONMIT}/$HOST/config_${CYCLE}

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
WHOAMI=`logname`

case $# in
1) if [ "$CYCLE" != '?' ] ; then
    echo "\n **M_ERROR  ** If one argument used then" | tee -a ${LOG_MIT}
    echo "               it must be '?', please !" | tee -a ${LOG_MIT}
    echo "               See informations below...\n" | tee -a ${LOG_MIT}
    CYCLE="?"
   fi ;;
2) cycle=`echo $CYCLE | tr [A-Z] [a-z]`
   LOCAL_DIR=`pwd`
   if [ "$LOCAL_DIR" != "$MITRA_HOME" ] ; then
    echo "\n **M_ERROR  ** Please create your local directory name : mitraille" | tee -a ${LOG_MIT}
    echo "LOCAL_DIR=$LOCAL_DIR MITRA_HOME=$MITRA_HOME" | tee -a ${LOG_MIT}
    echo "               ( for mitraillette and test.ref files and CYCLE jobs directory )" | tee -a ${LOG_MIT}
    echo "               See informations below...\n" | tee -a ${LOG_MIT}
    CYCLE="?"
   else
    if [ ! -d "$LOCAL_DIR/$cycle" ] || [ ! -a "$PRO_FILE" ] ] ; then
     echo "\n **M_ERROR  ** If two arguments used then" | tee -a ${LOG_MIT}
     echo "               the first must be an existing directory named CYCLE" | tee -a ${LOG_MIT}
     echo "               in upper case characters format," | tee -a ${LOG_MIT}
     echo "               the second must be an existing file (PRO_FILE format)," | tee -a ${LOG_MIT}
     echo "               See informations below...\n" | tee -a ${LOG_MIT}
     CYCLE="?"
    else
     echo "\n **M_INFO   ** Arguments are valid, Go ahead !\n" | tee -a ${LOG_MIT}
    fi
   fi ;;
*) echo "\n **M_ERROR  ** One or two arguments needed, please !" | tee -a ${LOG_MIT}
   echo "               See informations below...\n" | tee -a ${LOG_MIT}
   CYCLE="?" ;;
esac

if [ "$CYCLE" = '?' -o "$CYCLE" = '-?' -o "$CYCLE" = '-h' -o "$CYCLE" = '-help' -o "$CYCLE" = '--h' ] ; then
cat << EOCAT | tee -a ${LOG_MIT}

Well, in a brief:
1) Make your PRO_FILE text file containing lines
xxxx ref_exe your_exe
where xxxx = mitraillette configuration to run
      ref_exe = reference binary (to be obtained by gget)
      your_exe = full path to your binary (optional)
2) Make directory \$MITRA_HOME/cycle/
3) If you want to have your own prototype scripts copy them to
\$MITRA_HOME/cycle/
4) If you need your own namelists have them in a directory like somenamelistdirectory/cycle/
5) If any of 3 or 4 is the case ame your copy of mitraillette.x
and put your directories with scripts and/or namelists to the beginning of the script.
6) Run mitraillette.x CYCLE yourPRO_FILE 
where CYCLE is cycle in upper-case.
7) Your chain scripts will have been created in \$MITRA_HOME/cycle/.
Run \$MITRA_HOME/test.xNNNN where NNNN is the chain ID (a number) to start the chain of jobs.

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

# Get settings for one job: Memory, time, Processors, nodes, threads ...
getprofil () {
 pickProfile=$(awk "\$1==\"$1\" { print \$0;exit }" $REF_JOBSDIR/$HOST/profil_table)
 eval $2=$(echo ${pickProfile} | awk '{ print $2}')
 eval $3=$(echo ${pickProfile} | awk '{ print $3}')
 eval $4=$(echo ${pickProfile} | awk '{ print $4}')
 eval $5=$(echo ${pickProfile} | awk '{ print $5}')
 eval $6=$(echo ${pickProfile} | awk '{ print $6}')
 eval $7=$(echo ${pickProfile} | awk '{ print $7}')
 eval $8=$(echo ${pickProfile} | awk '{ print $8}')
}

function set_job 
{
strJOB_NAME=$1
strCODE_NAME=$2
strCOMMENT=$3
# We distinguish between NBPROCT which matches the namelist variable "NPROC",
#  and NBPROCS which is the total number of processors which appears in the job header (NBPROCS >= NBPROCT).
 getjob JOB $strJOB_NAME
 getprofil $strJOB_NAME job_maxmem job_walltime job_cputime job_nproc_io job_nprocs job_nnode job_nthreads

  NBPROCA=`echo $job_nproc_io | awk '{printf("%d",$0)}'` # matches with namelist variable "NPROC_IO"
  NBPROCS=`echo $job_nprocs | awk '{printf("%d",$0)}'` # total number of processors
  NBNODES=`echo $job_nnode | awk '{printf("%d",$0)}'`
  NB_THREADS=`echo $job_nthreads | awk '{printf("%d",$0)}'`
  NBPROCT=$(( $NBPROCS - $NBPROCA ))                       # matches with namelist variable "NPROC"
  NBPRSNO=$(( $NBPROCS / $NBNODES ))
  NBPROCB=9999 # currently not used, could be affected to a new feature in the future
  cat $MULTIHEADER $REF_JOBSDIR/$HOST/config_${CYCLE} $MTR_LOC_FILE $JOB $JOBTRAILER | \
  sed  -e "s/jobname/O${strCODE_NAME}/" -e "s/seqn/$seqn/" \
       -e "s/nb_procs/${NBPROCS}/" -e "s/nb_proct/${NBPROCT}/" -e "s/nb_proca/${NBPROCA}/" -e "s/nb_procb/${NBPROCB}/" \
       -e "s/nb_nodes/${NBNODES}/" \
       -e "s/nb_prsno/${NBPRSNO}/" \
       -e "s/nb_thrd/${NB_THREADS}/" \
       -e "s/job_maxmem/$job_maxmem/" -e "s/job_walltime/$job_walltime/" -e "s/job_cputime/$job_cputime/" \
       -e "s/v_cycle/$CYCLE/" -e "s/gourou_bin/$GL_EGCO/" -e "s/my_own_bin/$UL_MOWN/" \
       -e "s/nam_path/$nam_path/" -e "s/mitra_pid/$MITRA_PID/" \
       > ${JOB_DIR}/${strCODE_NAME}.cjob
  ln -s ${JOB_DIR}/${strCODE_NAME}.cjob ${JOB_DIR}/chainjob_$seqn
  echo "$seqn : ${strCOMMENT} :  ${strCODE_NAME} " >> $LOG_FILE
  seqn=$(( $seqn + 1 ))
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

getprofil endjob job_maxmem job_walltime job_cputime job_nproc_io job_nprocs job_nnode job_nthreads
NBPROCS_END=`echo $job_nprocs | awk '{printf("%d",$0)}'`
NBNODES_END=`echo $job_nnode | awk '{printf("%d",$0)}'`
NB_THREADS_END=`echo $job_nthreads | awk '{printf("%d",$0)}'`
sed  -e "s/jobname/endjob/" -e "s/seqn//" \
     -e "s/job_maxmem/$job_maxmem/" -e "s/nb_thrd/${NB_THREADS_END}/" \
     -e "s/job_walltime/$job_walltime/" -e "s/job_cputime/$job_cputime/" \
     -e "s/nb_procs/${NBPROCS_END}/" \
     -e "s/nb_nodes/${NBNODES_END}/" \
     $MULTIHEADER > job_end.x${MITRA_PID}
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

nam_path=$(echo ${REF_NAMDIR}/${cycle}_${VERSIONMIT} | sed -e 's/\//\\\//g' -e 's/\$/\\\$/g')
#
echo "\n **M_INFO   ** Chaining validation jobs for cycle $CYCLE \n" | tee -a ${LOG_MIT}
#
# profiling of the validation business
#
echo "\n **M_INFO   ** Profiling of the validation read from $PRO_FILE \n" | tee -a ${LOG_MIT}


# Main loop for reading lines of PROFILE file and creating appropriated scripts in the same order of the PROFILE file
# -------------------------------------------------------------------------------------------------------------------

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

  # - Syntax is generally (maximal number of characters of identifier is 60):
  # if [ "$CODE_JOB" = 'identifier' ]                                                   ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "comment on 105 characters                                                                                " ; fi

  #---------------------------------------------------------------------------------------------------------------------
  # ===== LAM model light validation (small files) =====================================================================
  #---------------------------------------------------------------------------------------------------------------------

  # - Hydrostatic adiabatic E001 with Eulerian advection scheme (former AH1E)
  if [ "$CODE_JOB" = 'L3_FCTI_HYD_EUL_VFD_ADIAB_PGAL' ]                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD euler; DFI; Thin-layer                                                                      "  ; fi
  if [ "$CODE_JOB" = 'L3_FCTI_DHYD_EUL_VFD_ADIAB_PGAL' ]                              ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD euler; DFI; Deep-layer                                                                      "  ; fi

  # - Hydrostatic adiabatic E001 with semi-lagrangian 3 time-level advection (former AH1S)
  if [ "$CODE_JOB" = 'L3_FCTI_HYD_SL3_VFD_ADIAB_PGAL' ]                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl3tl; DFI; Thin-layer; VFD; no SLHD                                                        "  ; fi
  if [ "$CODE_JOB" = 'L3_FCTI_HYD_SL3_VFE_ADIAB_PGAL' ]                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl3tl; DFI; Thin-layer; VFE; no SLHD                                                        "  ; fi
  if [ "$CODE_JOB" = 'L3_FCTI_HYD_SL3_VFD_ADIAB_SLHD_PGAL' ]                          ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl3tl; DFI; Thin-layer; VFD; SLHD                                                           "  ; fi
  if [ "$CODE_JOB" = 'L3_FCTI_DHYD_SL3_VFD_ADIAB_PGAL' ]                              ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl3tl; DFI; Deep-layer; VFD; no SLHD                                                        "  ; fi

  # - Hydrostatic adiabatic E001 with semi-lagrangian 2 time-level advection (former AH1T)
  if [ "$CODE_JOB" = 'L3_FCTI_HYD_SL2_VFD_ADIAB_PGAL' ]                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl; DFI; Thin-layer; VFD; no SLHD                                                        "  ; fi
  if [ "$CODE_JOB" = 'L3_FCTI_HYD_SL2_VFE_ADIAB_PGAL' ]                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl; DFI; Thin-layer; VFE; no SLHD                                                        "  ; fi
  if [ "$CODE_JOB" = 'L3_FCTI_HYD_SL2_VFD_ADIAB_SLHD_PGAL' ]                          ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl; DFI; Thin-layer; VFD; SLHD                                                           "  ; fi
  if [ "$CODE_JOB" = 'L3_FCTI_DHYD_SL2_VFD_ADIAB_PGAL' ]                              ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl; DFI; Deep-layer; VFD; no SLHD                                                        "  ; fi

  # - Hydrostatic adiabatic E501 with Eulerian advection scheme (former AH5E)
  if [ "$CODE_JOB" = 'L3_C501_HYD_EUL_VFD_ADIAB_PGAL' ]                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 501HYD euler; no DFI; VFD; no SLHD                                                                 "  ; fi

  # - Hydrostatic adiabatic E501 with semi-lagrangian 2 time-level advection scheme (former AH5T)
  if [ "$CODE_JOB" = 'L3_C501_HYD_SL2_VFD_ADIAB_PGAL' ]                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 501HYD sl2tl; no DFI; VFD; no SLHD                                                                 "  ; fi
  if [ "$CODE_JOB" = 'L3_C501_HYD_SL2_VFE_ADIAB_PGAL' ]                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 501HYD sl2tl; no DFI; VFE; no SLHD                                                                 "  ; fi

  # - Hydrostatic adiabatic E401 with Eulerian advection scheme (former AH4E)
  if [ "$CODE_JOB" = 'L3_C401_HYD_EUL_VFD_ADIAB_PGAL' ]                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 401HYD euler; no DFI; VFD; no SLHD                                                                 "  ; fi

  # - Hydrostatic adiabatic E401 with semi-lagrangian 2 time-level advection scheme (former AH4T)
  if [ "$CODE_JOB" = 'L3_C401_HYD_SL2_VFD_ADIAB_PGAL' ]                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 401HYD sl2tl; no DFI; VFD; no SLHD                                                                 "  ; fi
  if [ "$CODE_JOB" = 'L3_C401_HYD_SL2_VFE_ADIAB_PGAL' ]                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 401HYD sl2tl; no DFI; VFE; no SLHD                                                                 "  ; fi

  # - Hydrostatic with Buizza physics E601 with Eulerian advection scheme (former AH6E)
  if [ "$CODE_JOB" = 'L3_C601_HYD_EUL_VFD_VSIPHY_PGAL' ]                              ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 601HYD euler; no DFI; VFD; no SLHD                                                                 "  ; fi

  # - Hydrostatic with Buizza physics E601 with semi-lagrangian 2 time-level advection scheme (former AH6T)
  if [ "$CODE_JOB" = 'L3_C601_HYD_SL2_VFD_VSIPHY_PGAL' ]                              ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 601HYD sl2tl; no DFI; VFD; no SLHD                                                                 "  ; fi
  if [ "$CODE_JOB" = 'L3_C601_HYD_SL2_VFE_VSIPHY_PGAL' ]                              ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 601HYD sl2tl; no DFI; VFE; no SLHD                                                                 "  ; fi

  # - Non-hydrostatic adiabatic E001 with Eulerian advection scheme (former AN1E)
  if [ "$CODE_JOB" = 'L3_FCTI_NHE_EUL_VFD_ADIAB_FROC' ]                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE euler; DFI; Thin-layer; FullPCiter                                                          "  ; fi
  if [ "$CODE_JOB" = 'L3_FCTI_DNHE_EUL_VFD_ADIAB_FROC' ]                              ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE euler; DFI; Deep-layer; FullPCiter                                                          "  ; fi

  # - Non-hydrostatic adiabatic E001 with semi-lagrangian 3 time-level advection scheme (former AN1S)
  if [ "$CODE_JOB" = 'L3_FCTI_NHE_SL3_VFD_ADIAB_RDBBC1_FROC' ]                        ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl3tl; DFI; Thin-layer; SI; RDbbc; VFD                                                      "  ; fi
  if [ "$CODE_JOB" = 'L3_FCTI_DNHE_SL3_VFD_ADIAB_RDBBC1_FROC' ]                       ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl3tl; DFI; Deep-layer; SI; RDbbc; VFD                                                      "  ; fi

  # - Non-hydrostatic adiabatic E001 with semi-lagrangian 2 time-level advection scheme (former AN1T)
  if [ "$CODE_JOB" = 'L3_FCTI_NHE_SL2_VFD_ADIAB_RDBBC1_PCF_FROC' ]                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl; DFI; Thin-layer; FullPC; RDbbc; ND4SYS=1; VFD                                        "  ; fi
  if [ "$CODE_JOB" = 'L3_FCTI_NHE_SL2_VFD_ADIAB_RDBBC1_PCC_FROC' ]                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl; DFI; Thin-layer; CheapPC; RDbbc; ND4SYS=1; VFD                                       "  ; fi
  if [ "$CODE_JOB" = 'L3_FCTI_NHE_SL2_VFD_ADIAB_RDBBC2_PCF_FROC' ]                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl; DFI; Thin-layer; FullPC; RDbbc; ND4SYS=2; VFD                                        "  ; fi
  if [ "$CODE_JOB" = 'L3_FCTI_DNHE_SL2_VFD_ADIAB_RDBBC1_PCF_FROC' ]                   ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl; DFI; Deep-layer; FullPC; RDbbc; ND4SYS=1; VFD                                        "  ; fi
  if [ "$CODE_JOB" = 'L3_FCTI_NHE_SL2_VFD_ADIAB_GWADV1_PCF_FROC' ]                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl; DFI; Thin-layer; FullPC; GWadv; ND4SYS=1; VFD                                        "  ; fi
  if [ "$CODE_JOB" = 'L3_FCTI_NHE_SL2_VFD_ADIAB_GWADV2_PCC_FROC' ]                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl; DFI; Thin-layer; CheapPC; GWadv; ND4SYS=2; VFD                                       "  ; fi
  if [ "$CODE_JOB" = 'L3_FCTI_NHE_SL2_VFD_ADIAB_GWADV2_PCF_FROC' ]                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl; DFI; Thin-layer; FullPC; GWadv; ND4SYS=2; VFD                                        "  ; fi
  if [ "$CODE_JOB" = 'L3_FCTI_NHE_SL2_VFE_ADIAB_GWADV1_PCF_FROC' ]                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl; DFI; Thin-layer; FullPC; GWadv; ND4SYS=1; VFE                                        "  ; fi
  if [ "$CODE_JOB" = 'L3_FCTI_DNHE_SL2_VFD_ADIAB_GWADV2_PCF_FROC' ]                   ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl; DFI; Deep-layer; FullPC; GWadv; ND4SYS=2; VFD                                        "  ; fi

  # - Hydrostatic 1D model E001 with semi-lagrangian 2 time-level advection scheme. ARPEGE-ALADIN physics (former AHUT)
  if [ "$CODE_JOB" = 'L1_FCST_HYD_SL2_VFD_ARPPHY1D' ]                                 ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD-1D sl2tl with ARPEGE/ALADIN physics; VFD                                                    "  ; fi

  # - Hydrostatic 1D model E001 with semi-lagrangian 2 time-level advection scheme. AROME physics (former ARUT)
  if [ "$CODE_JOB" = 'L1_FCST_HYD_SL2_VFD_AROPHY1D' ]                                 ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD-1D sl2tl with AROME physics; VFD                                                            "  ; fi

  # - Hydrostatic 2D model adiabatic E001 with semi-lagrangian 3 time-level advection scheme (former AH2S)
  if [ "$CODE_JOB" = 'L2_FCTI_HYD_SL3_VFD_ADIAB' ]                                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD-2D sl3tl; DFI; VFD                                                                          "  ; fi

  # - Hydrostatic 2D model adiabatic E001 with semi-lagrangian 2 time-level advection scheme (former AH2T)
  if [ "$CODE_JOB" = 'L2_FCTI_HYD_SL2_VFD_ADIAB' ]                                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD-2D sl2tl; DFI; VFD                                                                          "  ; fi

  # - Non-hydrostatic 2D model adiabatic E001 with semi-lagrangian 3 time-level advection scheme (former AN2S)
  if [ "$CODE_JOB" = 'L2_FCST_NHE_SL3_VFD_ADIAB' ]                                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE-2D sl3tl; no DFI; SI; VFD                                                                   "  ; fi

  # - Non-hydrostatic 2D model adiabatic E001 with semi-lagrangian 2 time-level advection scheme (former AN2T)
  if [ "$CODE_JOB" = 'L2_FCTI_NHE_SL2_VFD_ADIAB_RDBBC1_PCF_SETTLS' ]                  ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE-2D sl2tl; DFI; FullPC with SETTLS; RDbbc; ND4SYS=1; VFD                                     "  ; fi
  if [ "$CODE_JOB" = 'L2_FCTI_NHE_SL2_VFD_ADIAB_RDBBC1_PCF_NESC' ]                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE-2D sl2tl; DFI; FullPC with NESC; RDbbc; ND4SYS=1; VFD                                       "  ; fi
  if [ "$CODE_JOB" = 'L2_FCTI_NHE_SL2_VFD_ADIAB_GWADV2_PCF_NESC' ]                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE-2D sl2tl; DFI; FullPC with NESC; GWadv; ND4SYS=2; VFD                                       "  ; fi

  #---------------------------------------------------------------------------------------------------------------------
  # ===== LAM model light validation (fullpos) =========================================================================
  #---------------------------------------------------------------------------------------------------------------------

  # - Off-line FULLPOS; 927-like; Hydrostatic model (former AH9E)
  if [ "$CODE_JOB" = 'GM_FPOF_HYD_SPLELAM_COU' ]                                      ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD E927-NFPOS2 COU                                                                             "  ; fi
  if [ "$CODE_JOB" = 'GM_FPOF_HYD_SPLELAM_ARU' ]                                      ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD E927-NFPOS2 ARU                                                                             "  ; fi
  if [ "$CODE_JOB" = 'L3_FPOF_HYD_SPLELAM_ARUNES' ]                                   ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD EE927-NFPOS2 ARUNES                                                                         "  ; fi

  # - Full-POS tests (former AHFE):
  if [ "$CODE_JOB" = 'L3_FPOF_HYD_MODEL' ]                                            ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 903HYD FPOS MOD; LELAM=T; CFPFMT=MODEL; OFF-LINE                                                   "  ; fi
  if [ "$CODE_JOB" = 'L3_FPOF_HYD_GPLELAM_CI_GRI1' ]                                  ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 903HYD FPOS GRI1; LELAM=T; CFPFMT=LELAM; C+I; OFF-LINE                                             "  ; fi
  if [ "$CODE_JOB" = 'L3_FPOF_HYD_GPLELAM_CI_GRI2' ]                                  ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 903HYD FPOS GRI2; LELAM=T; CFPFMT=LELAM; C+I; OFF-LINE                                             "  ; fi
  if [ "$CODE_JOB" = 'L3_FPOF_HYD_GPLALON_LAL' ]                                      ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 903HYD FPOS LAL; LELAM=T; CFPFMT=LALON; OFF-LINE                                                   "  ; fi
  if [ "$CODE_JOB" = 'L3_FPOF_HYD_GPLELAM_CIE_LAM1' ]                                 ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 903HYD FPOS LAM1; LELAM=T; CFPFMT=LELAM; C+I+E; OFF-LINE                                           "  ; fi
  if [ "$CODE_JOB" = 'GM_FPOF_HYD_SPLELAM_CIE_LAM2' ]                                 ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 903HYD FPOS LAM2=E927; LELAM=F; CFPFMT=LELAM; C+I+E; OFF-LINE                                      "  ; fi
  if [ "$CODE_JOB" = 'L3_FPOF_HYD_GPLALON_OPE2_ARPPHYISBA' ]                          ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD FPOS OPE2; LELAM=T; CFPFMT=LALON; OFF-LINE                                                  "  ; fi
  if [ "$CODE_JOB" = 'L3_FPOF_HYD_GPLELAM_CI_OPEX' ]                                  ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD FPOS OPEX; LELAM=T; CFPFMT=LELAM; C+I; OFF-LINE                                             "  ; fi
  if [ "$CODE_JOB" = 'L3_FPIN_HYD_MODEL_ARPPHYISBA' ]                                 ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD FPOS INL; LELAM=T; CFPFMT=MODEL; IN-LINE                                                    "  ; fi

  # - Full-POS tests to make SURFEX surface fields (former AHME):
  if [ "$CODE_JOB" = 'GM_FPOF_HYD_SURFLELAM' ]                                        ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD FPOS LAMARS; LELAM=F; CFPFMT=LELAM; C+I+E; OFF-LINE                                         "  ; fi

  #---------------------------------------------------------------------------------------------------------------------
  # ===== LAM model complementary validation ===========================================================================
  #---------------------------------------------------------------------------------------------------------------------

  # - Testing Incrimental DFI with SL2TL advection scheme (former AGIT):
  if [ "$CODE_JOB" = 'L3_FCTI_HYD_SL2_VFE_ARPPHYISBA_TSTDFI_FRAN' ]                   ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl (IDFI test); DFI                                                                      "  ; fi

  # - Hydrostatic oper-type of E001 (2TLSL+oper physics) (former AG1T):
  if [ "$CODE_JOB" = 'L3_FCTI_HYD_SL2_VFE_ARPPHYSFEX_FRAN' ]                          ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl (cf. oper); DFI                                                                       "  ; fi

  # - Hydrostatic LACE-ALARO-type of E001 (2TLSL+ALARO physics) (former AA1T):
  if [ "$CODE_JOB" = 'L3_FCTI_HYD_SL2_VFD_ALRPHYISBA_OLDLACE' ]                       ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl (cf. ALARO old version); DFI                                                          "  ; fi
  if [ "$CODE_JOB" = 'L3_FCTI_HYD_SL2_VFE_ALRPHYISBA_LACE' ]                          ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl (cf. ALARO recent version); DFI                                                       "  ; fi

  # - Hydrostatic rotated Mercator GRANLMRT domain E001 (12 hour+2TLSL+oper physics) (former AC1T):
  if [ "$CODE_JOB" = 'L3_FCTI_HYD_SL2_VFE_ARPPHYISBA_GRANLMRT' ]                      ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl (rot. Mercator GRANLMRT); DFI                                                         "  ; fi

  # - Non-hydrostatic rotated Mercator GRANLMRT domain E001 (12 hour+2TLSL+oper physics) (former AC1U):
  if [ "$CODE_JOB" = 'L3_FCTI_NHE_SL2_VFD_ARPPHYISBA_GRANLMRT' ]                      ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl (rot. Mercator GRANLMRT); DFI                                                         "  ; fi

  # - NH and HYD AROME E001 with physics (former AR1T):
  if [ "$CODE_JOB" = 'L3_FCST_NHE_SL2_VFD_AROPHYSFEX_GWADV2_PCCMAD_AROMALP1300' ]     ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl (cf. AROME); no DFI; CheapPC with NESC; GWadv; ND4SYS=2; COMAD                        "  ; fi
  if [ "$CODE_JOB" = 'L3_FCST_NHE_SL2_VFD_AROPHYSFEX_GWADV2_PCC_AROMALP1300' ]        ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl (cf. AROME); no DFI; CheapPC with NESC; GWadv; ND4SYS=2                               "  ; fi
  if [ "$CODE_JOB" = 'L3_FCST_NHE_SL2_VFD_AROPHYSFEX_GWADV2_PCF_AROMALP1300' ]        ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl (cf. AROME); no DFI; FullPC with NESC; GWadv; ND4SYS=2                                "  ; fi
  if [ "$CODE_JOB" = 'L3_FCST_HYD_SL2_VFD_AROPHYSFEX_MAD_AROMALP1300' ]               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl (cf. AROME); no DFI; SI with SETTLS; COMAD                                            "  ; fi
  if [ "$CODE_JOB" = 'L3_FCST_HYD_SL2_VFD_AROPHYSFEX_AROMALP1300' ]                   ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl (cf. AROME); no DFI; SI with SETTLS                                                   "  ; fi
  if [ "$CODE_JOB" = 'L3_FCST_NHE_SL2_VFD_AROPHYSFEX_GWADV2_PCCMADIOS_AROMALP1300' ]  ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl (cf. AROME); no DFI; CheapPC with NESC; GWadv; ND4SYS=2; COMAD; io_server             "  ; fi
  if [ "$CODE_JOB" = 'L3_FCST_NHE_SL2_VFD_AROPHYSFEX_GWADV2_PCFMAD_AROMALP1300' ]     ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl (cf. AROME); no DFI; FullPC with NESC; GWadv; ND4SYS=2; COMAD                         "  ; fi
  if [ "$CODE_JOB" = 'L3_FCST_NHE_SL2_VFD_AROPHYSFEX_GWADV2_PCFMADIOS_AROMALP1300' ]  ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl (cf. AROME); no DFI; FullPC with NESC; GWadv; ND4SYS=2; COMAD; io_server              "  ; fi

  # - Conf E923 / clim files preparation (former AXCX):
  if [ "$CODE_JOB" = 'L3_C923_LELAM_LACE' ]                                           ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf E923; make clim LELAM_LACE                                                                         "  ; fi
  if [ "$CODE_JOB" = 'L3_C923_LELAM_FRANCE' ]                                         ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf E923; make clim LELAM_FRANCE                                                                       "  ; fi
  if [ "$CODE_JOB" = 'L3_C923_LELAM_REUNION' ]                                        ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf E923; make clim LELAM_REUNION                                                                      "  ; fi
  if [ "$CODE_JOB" = 'L3_C923_LALON_FRANX01' ]                                        ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf E923; make clim LALON_FRANX01                                                                      "  ; fi

  # - Makepgd / make PGD file for AROME (former AXSY):
  if [ "$CODE_JOB" = 'L3_PGDI_LELAM_FRANCE' ]                                         ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "make PGD file for AROME LELAM_FRANCE                                                                    "  ; fi

  #---------------------------------------------------------------------------------------------------------------------
  # ===== Global model light validation ECO ============================================================================
  #---------------------------------------------------------------------------------------------------------------------

  # - Hydrostatic eulerian adiabatic configuration 001 (former AHEA):
  if [ "$CODE_JOB" = 'GM_FCST_HYD_EUL_VFD_ADIAB_TL031U' ]                             ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD euler adiab TL031L15c1; no DFI; Thin-layer                                                  "  ; fi
  if [ "$CODE_JOB" = 'GM_FCST_DHYD_EUL_VFD_ADIAB_TL031U' ]                            ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD euler adiab TL031L15c1; no DFI; Deep-layer                                                  "  ; fi

  # - Hydrostatic SL3TL semi-lagrangian adiabatic configuration 001 (former AHSA):
  if [ "$CODE_JOB" = 'GM_FCST_HYD_SL3_VFD_ADIAB_TL031U' ]                             ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl3tl adiab TL031L15c1; no DFI; Thin-layer                                                  "  ; fi
  if [ "$CODE_JOB" = 'GM_FCST_DHYD_SL3_VFD_ADIAB_TL031U' ]                            ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl3tl adiab TL031L15c1; no DFI; Deep-layer                                                  "  ; fi

  # - Hydrostatic SL2TL semi-lagrangian adiabatic configuration 001 (former AHLA):
  if [ "$CODE_JOB" = 'GM_FCST_HYD_SL2_VFD_ADIAB_EXTCLA_VESL_TL031U' ]                 ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL031L15c1; no DFI; Thin-layer; classic extrapol; VESL                          "  ; fi
  if [ "$CODE_JOB" = 'GM_FCST_HYD_SL2_VFD_ADIAB_SETTLS_VESL_TL031U' ]                 ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL031L15c1; no DFI; Thin-layer; SETTLS; VESL                                    "  ; fi
  if [ "$CODE_JOB" = 'GM_FCST_HYD_SL2_VFD_ADIAB_EXTCLA_XIDT_TL031U' ]                 ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL031L15c1; no DFI; Thin-layer; classic extrapol; XIDT                          "  ; fi
  if [ "$CODE_JOB" = 'GM_FCST_HYD_SL2_VFD_ADIAB_SETTLS_XIDT_TL031U' ]                 ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL031L15c1; no DFI; Thin-layer; SETTLS; XIDT                                    "  ; fi
  if [ "$CODE_JOB" = 'GM_FCST_DHYD_SL2_VFD_ADIAB_SETTLS_XIDT_TL031U' ]                ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL031L15c1; no DFI; Deep-layer; SETTLS; XIDT                                    "  ; fi

  # - Hydrostatic eulerian adiabatic configuration 001 (stretched-tilted) (former AHEH):
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_EUL_VFD_ADIAB_TL030S' ]                             ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD euler adiab TL030L15c2.4; DFI; Thin-layer                                                   "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_DHYD_EUL_VFD_ADIAB_TL030S' ]                            ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD euler adiab TL030L15c2.4; DFI; Deep-layer                                                   "  ; fi

  # - Hydrostatic SL3TL semi-Lagrangian adiabatic configuration 001 (stretched-tilted) (former AHSH):
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL3_VFD_ADIAB_TL030S' ]                             ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl3tl adiab TL030L15c2.4; DFI; Thin-layer                                                   "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_DHYD_SL3_VFD_ADIAB_TL030S' ]                            ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl3tl adiab TL030L15c2.4; DFI; Deep-layer                                                   "  ; fi

  # - Hydrostatic SL2TL semi-Lagrangian adiabatic configuration 001 (stretched-tilted) 'former AHLH):
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFD_ADIAB_EXTCLA_VESL_TL030S' ]                 ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL030L15c2.4; DFI; Thin-layer; classic extrapol; VESL; VFD                      "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFD_ADIAB_SETTLS_VESL_TL030S' ]                 ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL030L15c2.4; DFI; Thin-layer; SETTLS; VESL; VFD                                "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFD_ADIAB_EXTCLA_XIDT_TL030S' ]                 ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL030L15c2.4; DFI; Thin-layer; classic extrapol; XIDT; VFD                      "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFD_ADIAB_SETTLS_XIDT_TL030S' ]                 ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL030L15c2.4; DFI; Thin-layer; SETTLS; XIDT; VFD                                "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFD_ADIAB_SETTLS_XIDT_RW2TLFF_TL030S' ]         ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL030L15c2.4; DFI; Thin-layer; SETTLS; XIDT; VFD; RW2TLFF=1                     "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFD_ADIAB_LELTRA_XIDT_TL030S' ]                 ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL030L15c2.4; DFI; Thin-layer; LELTRA; XIDT; VFD                                "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFE_ADIAB_SETTLS_NDEC_TL030S' ]                 ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL030L15c2.4; DFI; Thin-layer; SETTLS; VFE                                      "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_RVFE_ADIAB_SETTLS_NDEC_TL030S' ]                ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL030L15c2.4; DFI; Thin-layer; SETTLS; RVFE                                     "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFD_ADIAB_SETTLS_XIDT_NDPSFI_TL030S' ]          ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL030L15c2.4; DFI; Thin-layer; SETTLS; XIDT; VFD; NDPSFI=1                      "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFD_ADIAB_SETTLS_XIDT_SPRTSPQ_TL030S' ]         ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL030L15c2.4; DFI; Thin-layer; SETTLS; XIDT; VFD; SPRTSPQ                       "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFD_ADIAB_SETTLS_XIDT_SPRTGPQ_TL030S' ]         ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL030L15c2.4; DFI; Thin-layer; SETTLS; XIDT; VFD; SPRTGPQ                       "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFD_ADIAB_SETTLS_XIDT_MSLHD_TL030S' ]           ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL030L15c2.4; DFI; Thin-layer; SETTLS; XIDT; VFD; MSLHD                         "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFD_ADIAB_SETTLS_XIDT_SSLHD_TL030S' ]           ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL030L15c2.4; DFI; Thin-layer; SETTLS; XIDT; VFD; SSLHD                         "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFD_ADIAB_SETTLS_XIDT_OSLHD_TL030S' ]           ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL030L15c2.4; DFI; Thin-layer; SETTLS; XIDT; VFD; old SLHD                      "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFD_ADIAB_SETTLS_XIDT_SLHD_TL030S' ]            ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL030L15c2.4; DFI; Thin-layer; SETTLS; XIDT; VFD; SLHD                          "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFD_ADIAB_PCF_NDEC_TL030S' ]                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL030L15c2.4; DFI; Thin-layer; FullPc; VFD                                      "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFE_ADIAB_SETTLS_NDEC_RW2TLFF_RFRIC_TL030S' ]   ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL030L15c2.4; DFI; Thin-layer; SETTLS; VFE; RW2TLFF=1; RFRIC                    "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_DHYD_SL2_VFE_ADIAB_SETTLS_NDEC_TL030S' ]                ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl adiab TL030L15c2.4; DFI; Deep-layer; SETTLS; VFE                                      "  ; fi

  # - Hydrostatic eulerian diabatic configuration 001 (stretched-tilted) (former MHEH)
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_EUL_VFD_ARPPHYISBA_TL030S' ]                        ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD euler diab TL030L15c2.4; DFI; Thin-layer                                                    "  ; fi

  # - Hydrostatic SL3TL semi-Lagrangian diabatic configuration 001 (stretched-tilted) (former MHSH):
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL3_VFD_ARPPHYISBA_TL030S' ]                        ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl3tl diab TL030L15c2.4; DFI; Thin-layer                                                    "  ; fi

  # - Hydrostatic SL2TL semi-Lagrangian diabatic configuration 001 (stretched-tilted) (former MHLH):
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFE_ARPPHYISBA_SETTLS_NDEC_TL030S' ]            ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl diab TL030L15c2.4; DFI; Thin-layer; SETTLS; VFE                                       "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFD_ARPPHYISBA_SETTLS_XIDT_NDPSFI_TL030S' ]     ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl diab TL030L15c2.4; DFI; Thin-layer; SETTLS; XIDT; VFD; NDPSFI=1                       "  ; fi

  # - Non-hydrostatic eulerian adiabatic configuration 001 (stretched-tilted) (former ANEY):
  if [ "$CODE_JOB" = 'GM_FCTI_NHE_EUL_VFD_ADIAB_SI_TL030S' ]                          ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE euler adiab TL030L15c2.4; DFI; Thin-layer; SI; VFD                                          "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_NHE_EUL_VFD_ADIAB_PCF_TL030S' ]                         ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE euler adiab TL030L15c2.4; DFI; Thin-layer; FullPc; VFD                                      "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_DNHE_EUL_VFD_ADIAB_PCF_TL030S' ]                        ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE euler adiab TL030L15c2.4; DFI; Deep-layer; FullPc; VFD                                      "  ; fi

  # - Non-hydrostatic SL3TL semi-Lagrangian adiabatic configuration 001 (stretched-tilted) (former ANSY):
  if [ "$CODE_JOB" = 'GM_FCTI_NHE_SL3_VFD_ADIAB_RDBBC1_TL030S' ]                      ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl3tl adiab TL030L15c2.4; DFI; Thin-layer; SI; RDbbc; VFD                                   "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_DNHE_SL3_VFD_ADIAB_RDBBC1_TL030S' ]                     ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl3tl adiab TL030L15c2.4; DFI; Deep-layer; SI; RDbbc; VFD                                   "  ; fi

  # - Non-hydrostatic SL2TL semi-Lagrangian adiabatic configuration 001 (stretched-tilted) (former ANLY):
  if [ "$CODE_JOB" = 'GM_FCTI_NHE_SL2_VFD_ADIAB_RDBBC1_SI_TL030S' ]                   ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl adiab TL030L15c2.4; DFI; Thin-layer; SI; RDbbc; ND4SYS=1; VFD                         "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_NHE_SL2_VFD_ADIAB_RDBBC1_PCF_TL030S' ]                  ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl adiab TL030L15c2.4; DFI; Thin-layer; FullPc; RDbbc; ND4SYS=1; VFD                     "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_NHE_SL2_VFD_ADIAB_RDBBC1_PCC_TL030S' ]                  ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl adiab TL030L15c2.4; DFI; Thin-layer; CheapPc; RDbbc; ND4SYS=1; VFD                    "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_NHE_SL2_VFD_ADIAB_RDBBC2_PCC_TL030S' ]                  ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl adiab TL030L15c2.4; DFI; Thin-layer; CheapPc; RDbbc; ND4SYS=2; VFD                    "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_DNHE_SL2_VFD_ADIAB_RDBBC1_PCF_TL030S' ]                 ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl adiab TL030L15c2.4; DFI; Deep-layer; FullPc; RDbbc; ND4SYS=1; VFD                     "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_NHE_SL2_VFD_ADIAB_GWADV1_SI_TL030S' ]                   ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl adiab TL030L15c2.4; DFI; Thin-layer; SI; GWadv; ND4SYS=1; VFD                         "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_NHE_SL2_VFD_ADIAB_GWADV1_PCF_TL030S' ]                  ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl adiab TL030L15c2.4; DFI; Thin-layer; FullPc; GWadv; ND4SYS=1; VFD                     "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_NHE_SL2_VFD_ADIAB_GWADV1_PCC_TL030S' ]                  ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl adiab TL030L15c2.4; DFI; Thin-layer; CheapPc; GWadv; ND4SYS=1; VFD                    "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_NHE_SL2_VFD_ADIAB_GWADV2_PCC_TL030S' ]                  ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl adiab TL030L15c2.4; DFI; Thin-layer; CheapPc; GWadv; ND4SYS=2; VFD                    "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_DNHE_SL2_VFD_ADIAB_GWADV2_PCC_TL030S' ]                 ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl adiab TL030L15c2.4; DFI; Deep-layer; CheapPc; GWadv; ND4SYS=2; VFD                    "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_NHE_SL2_VFE_ADIAB_GWADV1_PCF_TL030S' ]                  ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl adiab TL030L15c2.4; DFI; Thin-layer; FullPc; GWadv; ND4SYS=1; VFE                     "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_NHE_SL2_VFE_ADIAB_GWADV1_PCC_TL030S' ]                  ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl adiab TL030L15c2.4; DFI; Thin-layer; CheapPc; GWadv; ND4SYS=1; VFE                    "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_NHE_SL2_VFE_ADIAB_GWADV2_PCC_TL030S' ]                  ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl adiab TL030L15c2.4; DFI; Thin-layer; CheapPc; GWadv; ND4SYS=2; VFE                    "  ; fi

  # - Non-hydrostatic eulerian diabatic configuration 001 (stretched-tilted) (former MNEY):
  if [ "$CODE_JOB" = 'GM_FCTI_NHE_EUL_VFD_ARPPHYISBA_SI_TL030S' ]                     ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE euler diab TL030L15c2.4; DFI; Thin-layer; SI; VFD                                           "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_NHE_EUL_VFD_ARPPHYISBA_PCF_TL030S' ]                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE euler diab TL030L15c2.4; DFI; Thin-layer; FullPc; VFD                                       "  ; fi

  # - Non-hydrostatic SL3TL semi-Lagrangian diabatic configuration 001 (stretched-tilted) (former MNSY):
  if [ "$CODE_JOB" = 'GM_FCTI_NHE_SL3_VFD_ARPPHYISBA_RDBBC1_TL030S' ]                 ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl3tl diab TL030L15c2.4; DFI; Thin-layer; SI; RDbbc; VFD                                    "  ; fi

  # - Non-hydrostatic SL2TL semi-Lagrangian diabatic configuration 001 (stretched-tilted) (former MNLY):
  if [ "$CODE_JOB" = 'GM_FCTI_NHE_SL2_VFD_ARPPHYISBA_GWADV1_PCF_TL030S' ]             ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl diab TL030L15c2.4; DFI; Thin-layer; FullPc; GWadv; ND4SYS=1; VFD                      "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_NHE_SL2_VFD_ARPPHYISBA_GWADV2_PCC_TL030S' ]             ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE sl2tl diab TL030L15c2.4; DFI; Thin-layer; CheapPc; GWadv; ND4SYS=2; VFD                     "  ; fi

  # - Hydrostatic eulerian adiabatic configuration 501 (former 5HEY)
  if [ "$CODE_JOB" = 'GM_C501_HYD_EUL_VFD_ADIAB' ]                                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 501HYD euler adiab TL031L15c1 and TL030L15c2.4; no DFI; VFD; no SLHD                               "  ; fi

  # - Hydrostatic SL2TL semi-lagrangian adiabatic configuration 501 (former 5HLY and 5HLZ)
  if [ "$CODE_JOB" = 'GM_C501_HYD_SL2_VFE_ADIAB' ]                                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 501HYD sl2tl adiab TL031L15c1 and TL030L15c2.4; no DFI; VFE; no SLHD                               "  ; fi
  if [ "$CODE_JOB" = 'GM_C501_HYD_SL2_VFE_ADIAB_SLHD' ]                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 501HYD sl2tl adiab TL031L15c1 and TL030L15c2.4; no DFI; VFE; SLHD                                  "  ; fi

  # - Hydrostatic eulerian adiabatic configuration 401 (former 4HEY)
  if [ "$CODE_JOB" = 'GM_C401_HYD_EUL_VFD_ADIAB' ]                                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 401HYD euler adiab TL031L15c1 and TL030L15c2.4; no DFI; VFD; no SLHD                               "  ; fi

  # - Hydrostatic SL2TL semi-lagrangian adiabatic configuration 401 (former 4HLY and 4HLZ)
  if [ "$CODE_JOB" = 'GM_C401_HYD_SL2_VFE_ADIAB' ]                                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 401HYD sl2tl adiab TL031L15c1 and TL030L15c2.4; no DFI; VFE; no SLHD                               "  ; fi
  if [ "$CODE_JOB" = 'GM_C401_HYD_SL2_VFE_ADIAB_SLHD' ]                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 401HYD sl2tl adiab TL031L15c1 and TL030L15c2.4; no DFI; VFE; SLHD                                  "  ; fi

  # - Hydrostatic configuration 601 with Eulerian advection scheme (former 6HEX)
  if [ "$CODE_JOB" = 'GM_C601_HYD_EUL_VFD_ADIAB' ]                                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 601HYD euler adiab; no DFI; VFD; no SLHD                                                           "  ; fi
  if [ "$CODE_JOB" = 'GM_C601_HYD_EUL_VFD_VSIPHY' ]                                   ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 601HYD euler with very simplified physics; no DFI; VFD; no SLHD                                    "  ; fi

  # - Hydrostatic configuration 601 with SL2TL advection scheme (former 6HLX)
  if [ "$CODE_JOB" = 'GM_C601_HYD_SL2_VFE_ADIAB' ]                                    ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 601HYD sl2tl adiab; no DFI; VFE; no SLHD                                                           "  ; fi
  if [ "$CODE_JOB" = 'GM_C601_HYD_SL2_VFE_VSIPHY' ]                                   ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 601HYD sl2tl with very simplified physics; no DFI; VFE; no SLHD                                    "  ; fi

  #---------------------------------------------------------------------------------------------------------------------
  # ===== Global model light validation ================================================================================
  #---------------------------------------------------------------------------------------------------------------------

  # - Hydrostatic eulerian diabatic configuration 501 (former 5HEX)
  if [ "$CODE_JOB" = 'GM_C501_HYD_EUL_VFD_SIM5PHYISBA' ]                              ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 501HYD euler with simplified physics TL107L70c1; no DFI; VFD; no SLHD                              "  ; fi

  # - Hydrostatic SL2TL semi-lagrangian diabatic configuration 501 (former 5HLX)
  if [ "$CODE_JOB" = 'GM_C501_HYD_SL2_VFE_SIM5PHYISBA' ]                              ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 501HYD sl2tl with simplified physics TL107L70c1; no DFI; VFE; no SLHD                              "  ; fi

  # - Hydrostatic eulerian diabatic configuration 401 (former 4HEX)
  if [ "$CODE_JOB" = 'GM_C401_HYD_EUL_VFD_SIM4PHYISBA' ]                              ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 401HYD euler with simplified physics TL107L70c1; no DFI; VFD; no SLHD                              "  ; fi

  # - Hydrostatic SL2TL semi-lagrangian diabatic configuration 401 (former 4HLX)
  if [ "$CODE_JOB" = 'GM_C401_HYD_SL2_VFE_SIM4PHYISBA' ]                              ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 401HYD sl2tl with simplified physics TL107L70c1; no DFI; VFE; no SLHD                              "  ; fi

  # - Off-line FULLPOS; 927-like; Hydrostatic model TL107c1 <-> TL798c2.4 (former FPFA and FPFB)
  if [ "$CODE_JOB" = 'GM_FPOF_HYD_SPGAUSS_L2H' ]                                      ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD FPOS L2H; CFPFMT=GAUSS; OFF-LINE                                                            "  ; fi
  if [ "$CODE_JOB" = 'GM_FPOF_HYD_SPGAUSS_H2L' ]                                      ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD FPOS H2L; CFPFMT=GAUSS; OFF-LINE                                                            "  ; fi

  # - Off-line Full-POS tests (former FPSA, FPGA, FPLA, FPLB):
  if [ "$CODE_JOB" = 'GM_FPOF_HYD_MODEL' ]                                            ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 903HYD FPOS; CFPFMT=MODEL; OFF-LINE                                                                "  ; fi
  if [ "$CODE_JOB" = 'GM_FPOF_HYD_GPGAUSS' ]                                          ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 903HYD FPOS; CFPFMT=GAUSS; OFF-LINE                                                                "  ; fi
  if [ "$CODE_JOB" = 'GM_FPOF_HYD_GPLALON_ARPPHYISBA' ]                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD FPOS 5 domains; CFPFMT=LALON; OFF-LINE                                                      "  ; fi
  if [ "$CODE_JOB" = 'GM_FPOF_NHE_GPLALON_ARPPHYISBA' ]                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE FPOS 5 domains; CFPFMT=LALON; OFF-LINE                                                      "  ; fi

  # - In-line Full-POS tests (former FILA and FILB):
  if [ "$CODE_JOB" = 'GM_FPIN_HYD_GPLALON_ARPPHYISBA' ]                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD FPOS 5 domains; CFPFMT=LALON; IN-LINE                                                       "  ; fi
  if [ "$CODE_JOB" = 'GM_FPIN_NHE_GPLALON_ARPPHYISBA' ]                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001NHE FPOS 5 domains; CFPFMT=LALON; IN-LINE                                                       "  ; fi

  # - Hydrostatic oper-type configuration 001 (2TLSL+oper physics) (former MHLI, MHLJ, MHLK)
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFE_ARPPHYISBA_SLT_IOSV_TL798S' ]               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl TL798L70c2.4; DFI; Standard Legendre transforms; IO_SERVER                            "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFE_ARPPHYISBA_FLT_IOSV_TL798S' ]               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl TL798L70c2.4; DFI; Fast Legendre transforms; IO_SERVER                                "  ; fi
  if [ "$CODE_JOB" = 'GM_FCTI_HYD_SL2_VFE_ARPPHYISBA_SLT_REST_TL798S' ]               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD sl2tl TL798L70c2.4; DFI; Standard Legendre transforms; Restart                              "  ; fi

  # - Conf 923 / clim files preparation (former C923):
  if [ "$CODE_JOB" = 'GM_C923_TL798S' ]                                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 923; domain=ARP METROPOLE                                                                          "  ; fi

  # - Configuration 901 (MARS file towards ARPEGE file) (former C901):
  if [ "$CODE_JOB" = 'GE_C901' ]                                                      ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 901                                                                                                "  ; fi

  # - Off-line FULL-POS, "LALON": makes filtering matrices via FULL-POS setup (former FPMB and FPMC).
  if [ "$CODE_JOB" = 'GM_FPMF_HYD_GPLALON_INRD' ]                                     ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD FPOS (makes filtering matrices; input RD matrices); CFPFMT=LALON; OFF-LINE                  "  ; fi
  if [ "$CODE_JOB" = 'GM_FPMF_HYD_GPLALON_CPRD' ]                                     ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD FPOS (makes filtering matrices; internal computation of RD matrices); CFPFMT=LALON; OFF-LINE"  ; fi

  #---------------------------------------------------------------------------------------------------------------------
  # ===== Global model addenda =========================================================================================
  #---------------------------------------------------------------------------------------------------------------------

  # - Transform files with a new set of vertical levels and test that these vertical levels can be used for LVFE_REGETA=T (former FPSU).
  if [ "$CODE_JOB" = 'GM_FPOF_HYD_MODEL_CHANGELEVELS' ]                               ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD FPOS; change set of vertical levels; OFF-LINE                                               "  ; fi

  # - Add NH variables or grid-point q on files (former FPSV).
  if [ "$CODE_JOB" = 'GM_FPOF_HYD_MODEL_ADDGPQ' ]                                     ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD FPOS; CFPFMT='MODEL'; add grid-point q; OFF-LINE                                            "  ; fi
  if [ "$CODE_JOB" = 'GM_FPOF_HYD_MODEL_ADDNHVAR' ]                                   ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Conf 001HYD FPOS; CFPFMT='MODEL'; add NH variables; OFF-LINE                                            "  ; fi

  # - Make dilatation/contraction matrices by former configuration 911 (former DILA):
  if [ "$CODE_JOB" = 'GM_DILA' ]                                                      ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Make dilatation-contraction matrices by former conf 911                                                 "  ; fi
  if [ "$CODE_JOB" = 'GM_DILA_HRES' ]                                                 ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Make dilatation-contraction matrices by former conf 911: high resolution                                "  ; fi

  # - Make reduced Gaussian grids via RGRID (former RGRI):
  if [ "$CODE_JOB" = 'GM_RGRI' ]                                                      ; then ; set_job ${CODE_JOB}.pjob $CODE_JOB "Make reduced Gaussian grids                                                                             "  ; fi

done # End of Main loop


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
