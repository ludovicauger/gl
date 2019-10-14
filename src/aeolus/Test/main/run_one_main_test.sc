#!/usr/bin/env csh

# this -v option is very usefull for debugging: #!/bin/csh -v

####################################################################
# a script to simplify running tests in Tests/main
# written by J. de Kloe, KNMI
#
# Modifications:
# 18-May-2009 J. de Kloe  initial version
# 15-Jun-2009 J. de Kloe  added optional conversion to ASCII
# 21-Jul-2009 J. de Kloe  modified to keep *.tmp files (for now) and added
#                         workaround to allow using old L1B files for test 106
# 27-Jul-2009 J. de Kloe  added an unlimit command
# 22-Mar-2010 J. de Kloe  added AuxCal file as L2BP input
# 18-Mar-2011 J. de Kloe  removed workaround for test 106
# 29-Apr-2011 J. de Kloe  adapted to the original csh shell which only
#                         accepts variable names upto 20 characters long
# 25-Aug-2011 J. de kloe  reorder statements a bit to have usefull output
#                         even in case of processor failure
# 25-Feb-2014 J. de Kloe  make loglevel an input setting
# 03-Jun-2016 J. de Kloe  capital "P" in Dummy_L2C_Processor
# 12-Aug-2016 J. de Kloe  allow use of optional AUXMRC input
#
####################################################################

set L2B_PROCESSOR       = L2B_processor
set DUMMY_L2C_PROCESSOR = Dummy_L2C_Processor
set ASCIICONVERTER      = Write_L2BC_Text_Product
set MAKEOPTIONSFILE     = ../../Makeoptions
set L2B_OPTIONS         =

set RM_command = `grep '^RM ' ${MAKEOPTIONSFILE} | awk '{print $3}'`
set RM_flags   = `grep '^RMFLAGS ' ${MAKEOPTIONSFILE} | awk '{print $3}'`

# filename without extension
set TESTNAME         = $1
set L1B_FILE         = $2
set AMD_FILE         = $3
set RBC_FILE         = $4
set AUXPAR_FILE      = $5
set AUXCLM_FILE      = $6
set AUXCAL_FILE      = $7
set OPT_AUXMRC_FILE  = $8
set TESTOUTPUT       = $9
set OUTPUTFILE       = $10
set STARTDATETIME    = $11
set STOPDATETIME     = $12
set STDOUT_LOG_LEVEL = $13
set N_ARGS           = $#argv

set N_INPUT_FILES = 6

if ( ${OPT_AUXMRC_FILE} != "NONE" ) then
  # OPT_AUXMRC_FILE
  set N_INPUT_FILES = 7
endif

if ( "${N_ARGS}" != "13" ) then
  echo "ERROR: nr. of arguments differs from the expected 12\!\!\!"
  goto usage
endif

set L1B_FILE_HDR = "${L1B_FILE}.HDR"
set L1B_FILE_DBL = "${L1B_FILE}.DBL"
../check_datafile_exists ${L1B_FILE_HDR}
set STATUS_L1B_FILE_HDR = ${status}
../check_datafile_exists ${L1B_FILE_DBL}
set STATUS_L1B_FILE_DBL = ${status}

set AMD_FILE_HDR = "${AMD_FILE}.HDR"
set AMD_FILE_DBL = "${AMD_FILE}.DBL"
../check_datafile_exists ${AMD_FILE_HDR}
set STATUS_AMD_FILE_HDR = ${status}
../check_datafile_exists ${AMD_FILE_DBL}
set STATUS_AMD_FILE_DBL = ${status}

set RBC_FILE_HDR = "${RBC_FILE}.HDR"
set RBC_FILE_DBL = "${RBC_FILE}.DBL"
../check_datafile_exists ${RBC_FILE_HDR}
set STATUS_RBC_FILE_HDR = ${status}
../check_datafile_exists ${RBC_FILE_DBL}
set STATUS_RBC_FILE_DBL = ${status}

../check_datafile_exists ${AUXPAR_FILE}
set STATUS_AUXPAR_FILE = ${status}

set AUXCLM_FILE_HDR = "${AUXCLM_FILE}.HDR"
set AUXCLM_FILE_DBL = "${AUXCLM_FILE}.DBL"
../check_datafile_exists ${AUXCLM_FILE_HDR}
set STATUS_AUXCLM_HDR = ${status}
../check_datafile_exists ${AUXCLM_FILE_DBL}
set STATUS_AUXCLM_DBL = ${status}

set AUXCAL_FILE_HDR = "${AUXCAL_FILE}.HDR"
set AUXCAL_FILE_DBL = "${AUXCAL_FILE}.DBL"
../check_datafile_exists ${AUXCAL_FILE_HDR}
set STATUS_AUXCAL_HDR = ${status}
../check_datafile_exists ${AUXCAL_FILE_DBL}
set STATUS_AUXCAL_DBL = ${status}

# check the optional input OPT_AUXMRC_FILE
if ( ${OPT_AUXMRC_FILE} != "NONE" ) then
  ../check_datafile_exists ${OPT_AUXMRC_FILE}
  set STATUS_AUXMRC_FILE = ${status}
  if ( ${STATUS_AUXMRC_FILE}   != "0" ) goto filemissing
endif

if ( ${STATUS_L1B_FILE_HDR} != "0" ) goto filemissing
if ( ${STATUS_L1B_FILE_DBL} != "0" ) goto filemissing
if ( ${STATUS_AMD_FILE_HDR} != "0" ) goto filemissing 
if ( ${STATUS_AMD_FILE_DBL} != "0" ) goto filemissing
if ( ${STATUS_RBC_FILE_HDR} != "0" ) goto filemissing
if ( ${STATUS_RBC_FILE_DBL} != "0" ) goto filemissing
if ( ${STATUS_AUXPAR_FILE}  != "0" ) goto filemissing
if ( ${STATUS_AUXCLM_HDR}   != "0" ) goto filemissing
if ( ${STATUS_AUXCLM_DBL}   != "0" ) goto filemissing
if ( ${STATUS_AUXCAL_HDR}   != "0" ) goto filemissing
if ( ${STATUS_AUXCAL_DBL}   != "0" ) goto filemissing

# construct some additional settings
set OUTPUTFILE_HDR = ${OUTPUTFILE}.HDR
set OUTPUTFILE_DBL = ${OUTPUTFILE}.DBL
set OUTPUTFILE_TXT = ${OUTPUTFILE}.TXT
set EXPECTEDTESTOUTPUT = ${TESTOUTPUT}.expected
set EXP_OUTPUTFILE_TXT = ${OUTPUTFILE_TXT}.${TESTNAME}.expected
set L2C_TESTOUTPUT = ${TESTOUTPUT}.L2C
set EXP_L2C_TESTOUTPUT = ${L2C_TESTOUTPUT}.expected
set TESTNR = `echo ${TESTNAME} | cut -c5-`
set L2C_OUTPUTFILE = `echo ${OUTPUTFILE} | sed -e "s/U_N_2B/U_N_2C/g"`
set L2C_OUTPUTFILE_HDR  = ${L2C_OUTPUTFILE}.HDR
set L2C_OUTPUTFILE_DBL  = ${L2C_OUTPUTFILE}.DBL
set L2C_OUTPUTFILE_TXT  = ${L2C_OUTPUTFILE}.TXT
set EXP_L2C_OUTFILE_TXT = ${L2C_OUTPUTFILE_TXT}.${TESTNAME}.expected

# adapt the Joborder template to create a valid L2B
# JobOrder file with correctly filled filenames and start/stop times

# these are the 10 values used (for now) to define the JobOrder
set VAL_STDOUT_LOG_LEVEL = ${STDOUT_LOG_LEVEL}
set VAL_STDERR_LOG_LEVEL = NOOP
#  Warning: NOOP is a non-standard level to prevent duplicate log messages
#  on the console while testing.
set VAL_JO_STARTDATETIME = ${STARTDATETIME}
set VAL_JO_ENDDATETIME   = ${STOPDATETIME}
# note that we need to escape any `/` characters that might be present
# in the path specification of these filenames (which will be used
# in the replace clause of sed below), hence the use of sed here as well
set VAL_JO_L1BFILENAME   = `echo ${L1B_FILE}    | sed -e 's/\//\\\//g' `
set VAL_JO_L2BAUXPAR     = `echo ${AUXPAR_FILE} | sed -e 's/\//\\\//g' `
set VAL_JO_AUXMETFILE    = `echo ${AMD_FILE}    | sed -e 's/\//\\\//g' `
set VAL_JO_AUXRBCFILE    = `echo ${RBC_FILE}    | sed -e 's/\//\\\//g' `
set VAL_JO_AUXCLMFILE    = `echo ${AUXCLM_FILE} | sed -e 's/\//\\\//g' `
set VAL_JO_AUXCALFILE    = `echo ${AUXCAL_FILE} | sed -e 's/\//\\\//g' `

set VAL_JO_N_INPUT_FILES = ${N_INPUT_FILES}

if ( ${OPT_AUXMRC_FILE} != "NONE" ) then
  set JOBORDER_INP_SECTION_TEMPLATEFILE = JobOrder.template_input_section.xml
  set JOBORDER_INP_SECTION              = JobOrder.input_section.${TESTNAME}.xml

  echo "Creating JobOrder input section file: ${JOBORDER_INP_SECTION}"
  \rm -f ${JOBORDER_INP_SECTION}

  set VAL_OPT_AUXMRC_FILE = `echo ${OPT_AUXMRC_FILE} | sed -e 's/\//\\\//g' `
  set VAL_JO_FILETYPE = AUX_MRC_1B
  set VAL_JO_FILENAMETYPE = Physical

  cat ${JOBORDER_INP_SECTION_TEMPLATEFILE} | \
        sed -e "s/JO_FILETYPE/${VAL_JO_FILETYPE}/g"            | \
        sed -e "s/JO_FILENAMETYPE/${VAL_JO_FILENAMETYPE}/g"    | \
        sed -e "s/JO_INPUTFILENAME/${VAL_OPT_AUXMRC_FILE}/g"   | \
        sed -e "s/JO_STARTDATETIME/${VAL_JO_STARTDATETIME}/g"  | \
        sed -e "s/JO_ENDDATETIME/${VAL_JO_ENDDATETIME}/g"      | \
        sed -e "s/JO_N_INPUT_FILES/${VAL_JO_N_INPUT_FILES}/g" > ${JOBORDER_INP_SECTION}
endif

set JOBORDERTEMPLATEFILE = JobOrder.template.xml
set JOBORDER             = JobOrder.${TESTNAME}.xml

echo "Creating JobOrder file: ${JOBORDER}"
\rm -f ${JOBORDER}

cat ${JOBORDERTEMPLATEFILE} | \
      sed -e "s/JO_STDOUT_LOG_LEVEL/${VAL_STDOUT_LOG_LEVEL}/g" | \
      sed -e "s/JO_STDERR_LOG_LEVEL/${VAL_STDERR_LOG_LEVEL}/g" | \
      sed -e "s/JO_STARTDATETIME/${VAL_JO_STARTDATETIME}/g"    | \
      sed -e "s/JO_ENDDATETIME/${VAL_JO_ENDDATETIME}/g"        | \
      sed -e "s/JO_L1BFILENAME/${VAL_JO_L1BFILENAME}/g"        | \
      sed -e "s/JO_L2BAUXPARFILENAME/${VAL_JO_L2BAUXPAR}/g"    | \
      sed -e "s/JO_AUXMETFILENAME/${VAL_JO_AUXMETFILE}/g" | \
      sed -e "s/JO_AUXRBCFILENAME/${VAL_JO_AUXRBCFILE}/g" | \
      sed -e "s/JO_AUXCLMFILENAME/${VAL_JO_AUXCLMFILE}/g" | \
      sed -e "s/JO_AUXCALFILENAME/${VAL_JO_AUXCALFILE}/g" | \
      sed -e "s/JO_N_INPUT_FILES/${VAL_JO_N_INPUT_FILES}/g" > ${JOBORDER}

if ( ${OPT_AUXMRC_FILE} != "NONE" ) then
  csplit -s ${JOBORDER} "/JO_PLACEHOLDER_FOR_OPTIONAL_INPUT_FILES/"
  mv xx00 part1
  mv xx01 part2
  mv ${JOBORDER} ${JOBORDER}.tmp
  cat part1 ${JOBORDER_INP_SECTION} part2 |\
    grep -v "/JO_PLACEHOLDER_FOR_OPTIONAL_INPUT_FILES/" > ${JOBORDER}
  ${RM_command} ${RM_flags} part1 part2 xx00 xx01
endif

# cleanup any old results
${RM_command} ${RM_flags} ${TESTOUTPUT}
${RM_command} ${RM_flags} ${TESTOUTPUT}.tmp
${RM_command} ${RM_flags} ${L2C_TESTOUTPUT}
${RM_command} ${RM_flags} ${L2C_TESTOUTPUT}.tmp
${RM_command} ${RM_flags} ${OUTPUTFILE_TXT}
${RM_command} ${RM_flags} ${OUTPUTFILE_TXT}.tmp
${RM_command} ${RM_flags} ${L2C_OUTPUTFILE_TXT}
${RM_command} ${RM_flags} ${L2C_OUTPUTFILE_TXT}.tmp
${RM_command} ${RM_flags} ${EXP_OUTPUTFILE_TXT}.tmp
${RM_command} ${RM_flags} ${EXP_L2C_OUTFILE_TXT}.tmp

# NOTE: the unlimit stacksize command is needed to prevent segmentation
#       faults in test106C in main when compiling with ifort.
#       See file Tools/diff_module.F90 around line 517 for details
unlimit stacksize

echo "executing command: ${L2B_PROCESSOR} ${JOBORDER} ${L2B_OPTIONS}"
${RM_command} ${RM_flags} ${TESTOUTPUT}.tmp
./${L2B_PROCESSOR} ${JOBORDER} ${L2B_OPTIONS} > ${TESTOUTPUT}.tmp
# check the text output of the test run
set STATUS_TEST_RUN = ${status}

# then first do the log line simplification to enable using xdiff
# on the output, even in case of a failure (which usually is the
# main readon for inspecting the output with xdiff anyway ...)
../simplify_logging_lines ${TESTOUTPUT}.tmp ${TESTOUTPUT} > /dev/null
${RM_command} ${RM_flags} ${TESTOUTPUT}.tmp

# now abort in case of failure
if ( ${STATUS_TEST_RUN} != "0" ) goto testfailed

# convert the HDR/DBL file pair to ascii
echo "executing command: ${ASCIICONVERTER} ${OUTPUTFILE}"
./${ASCIICONVERTER} ${OUTPUTFILE} > /dev/null

# run the dummy L2C Processor on the L2B product file
echo "executing command: ${DUMMY_L2C_PROCESSOR} ${OUTPUTFILE}"
${RM_command} ${RM_flags} ${L2C_TESTOUTPUT}.tmp
./${DUMMY_L2C_PROCESSOR} ${OUTPUTFILE} > ${L2C_TESTOUTPUT}.tmp

# check the text output of the test run
set STATUS_TEST_RUN = ${status}

# then first do the log line simplification to enable using xdiff
# on the output, even in case of a failure (which usually is the
# main readon for inspecting the output with xdiff anyway ...)
../simplify_logging_lines ${L2C_TESTOUTPUT}.tmp ${L2C_TESTOUTPUT} > /dev/null
${RM_command} ${RM_flags} ${L2C_TESTOUTPUT}.tmp

# now abort in case of failure
if ( ${STATUS_TEST_RUN} != "0" ) goto testfailed

# convert the HDR/DBL file pair to ascii
echo "executing command: ${ASCIICONVERTER} ${L2C_OUTPUTFILE}"
./${ASCIICONVERTER} ${L2C_OUTPUTFILE} > /dev/null

../compare_result_reals ${TESTOUTPUT} ${EXPECTEDTESTOUTPUT} ${TESTNR}
# check the text output of the test run
set STATUS_TEST_RUN = ${status}
if ( ${STATUS_TEST_RUN} != "0" ) goto testfailed

touch ${TESTNAME}.done

# rename the files to prevent filename clashes in case
# several tests use the same L2B product filename
mv ${OUTPUTFILE_TXT}  ${OUTPUTFILE_TXT}.${TESTNAME}
mv ${OUTPUTFILE_HDR}  ${OUTPUTFILE_HDR}.${TESTNAME}
mv ${OUTPUTFILE_DBL}  ${OUTPUTFILE_DBL}.${TESTNAME}

# compare the output files of the test run
${RM_command} ${RM_flags} ${OUTPUTFILE_TXT}.${TESTNAME}.tmp
cat ${OUTPUTFILE_TXT}.${TESTNAME}     | \
        grep -v Creation_Date | \
        grep -v Proc_Time     > ${OUTPUTFILE_TXT}.${TESTNAME}.tmp

../check_datafile_exists ${EXP_OUTPUTFILE_TXT}
set STATUS_TEST_RUN = ${status}
if ( ${STATUS_TEST_RUN} != "0" ) goto testfailed

${RM_command} ${RM_flags} ${EXP_OUTPUTFILE_TXT}.tmp
cat ${EXP_OUTPUTFILE_TXT} | \
       grep -v Creation_Date       | \
       grep -v Proc_Time           > \
       ${EXP_OUTPUTFILE_TXT}.tmp

../compare_result_reals ${OUTPUTFILE_TXT}.${TESTNAME}.tmp \
            ${EXP_OUTPUTFILE_TXT}.tmp ${TESTNR}A
set STATUS_TEST_RUN = ${status}
if ( ${STATUS_TEST_RUN} != "0" ) goto testfailed

touch ${TESTNAME}A.done

../compare_result_reals ${L2C_TESTOUTPUT} \
       ${EXP_L2C_TESTOUTPUT} ${TESTNR}B
# check the text output of the test run
set STATUS_TEST_RUN = ${status}
if ( ${STATUS_TEST_RUN} != "0" ) goto testfailed

touch ${TESTNAME}B.done

# rename the files to prevent filename clashes in case
# several tests use the same L2C product filename
mv ${L2C_OUTPUTFILE_TXT}  ${L2C_OUTPUTFILE_TXT}.${TESTNAME}
mv ${L2C_OUTPUTFILE_HDR}  ${L2C_OUTPUTFILE_HDR}.${TESTNAME}
mv ${L2C_OUTPUTFILE_DBL}  ${L2C_OUTPUTFILE_DBL}.${TESTNAME}

# compare the L2C output files of the test run
${RM_command} ${RM_flags} ${L2C_OUTPUTFILE_TXT}.${TESTNAME}.tmp
cat ${L2C_OUTPUTFILE_TXT}.${TESTNAME}     | \
        grep -v Creation_Date | \
        grep -v Proc_Time     > ${L2C_OUTPUTFILE_TXT}.${TESTNAME}.tmp

../check_datafile_exists ${EXP_L2C_OUTFILE_TXT}
set STATUS_TEST_RUN = ${status}
if ( ${STATUS_TEST_RUN} != "0" ) goto testfailed

${RM_command} ${RM_flags} ${EXP_L2C_OUTFILE_TXT}.tmp
cat ${EXP_L2C_OUTFILE_TXT} | \
       grep -v Creation_Date       | \
       grep -v Proc_Time           > \
       ${EXP_L2C_OUTFILE_TXT}.tmp

../compare_result_reals ${L2C_OUTPUTFILE_TXT}.${TESTNAME}.tmp \
            ${EXP_L2C_OUTFILE_TXT}.tmp ${TESTNR}C
set STATUS_TEST_RUN = ${status}
if ( ${STATUS_TEST_RUN} != "0" ) goto testfailed

touch ${TESTNAME}C.done

# successfull end of this script

# keep the tmp files for now, for our own convenience
# (allows easier manual running of ../../Tools/difftool)
#\rm *.tmp

exit 0

##############################################################################
# action to be performed when the test fails
##############################################################################
testfailed:
    exit 1

##############################################################################
# usage text to be printed in case of missing files
##############################################################################
filemissing:
  echo "One of the input files seems missing \!\!\!"
  if ( ${STATUS_L1B_FILE_HDR} != "0" ) then
    echo "The L1B HDR file seems missing"
  endif
  if ( ${STATUS_L1B_FILE_DBL} != "0" ) then
    echo "The L1B DBL file seems missing"
  endif
  if ( ${STATUS_AMD_FILE_HDR} != "0" ) then
    echo "The AMD HDR file seems missing"
  endif
  if ( ${STATUS_AMD_FILE_DBL} != "0" ) then
    echo "The AMD DBL file seems missing"
  endif
  if ( ${STATUS_RBC_FILE_HDR} != "0" ) then
    echo "The RBC HDR file seems missing"
  endif
  if ( ${STATUS_RBC_FILE_DBL} != "0" ) then
    echo "The RBC DBL file seems missing"
  endif
  if ( ${STATUS_AUXPAR_FILE}  != "0" ) then
    echo "The AUX PAR file seems missing"
  endif
  if ( ${STATUS_AUXCLM_HDR}  != "0" ) then
    echo "The AUX CLM HDR file seems missing"
  endif
  if ( ${STATUS_AUXCLM_DBL}  != "0" ) then
    echo "The AUX CLM DBL file seems missing"
  endif

  if ( ${STATUS_AUXCAL_HDR}  != "0" ) then
    echo "The AUX CAL HDR file seems missing"
  endif
  if ( ${STATUS_AUXCAL_DBL}  != "0" ) then
    echo "The AUX CAL DBL file seems missing"
  endif

  exit 1

##############################################################################
# usage text to be printed in case of problems
##############################################################################
usage:
  echo "usage:"
  echo ""
  echo "run_one_main_test.sc [TESTNAME] [L1B_FILE] [AMD_FILE] [RBC_FILE] \"
  echo "           [AUXPAR_FILE] [AUXCLM_FILE] [AUXCAL_FILE] [TESTOUTPUT] \"
  echo "           [OUTPUTFILE] [STARTDATETIME] [STOPDATETIME]"
  echo ""
  echo "*** Note that EE filenames [DBL/HDR pairs] should be given without"
  echo "    extension"

  # test prints
  echo "Current variable settings:"
  echo ""
  echo "L2B_PROCESSOR       = ${L2B_PROCESSOR}"
  echo "L2B_OPTIONS         = ${L2B_OPTIONS}"
  echo "DUMMY_L2C_PROCESSOR = ${DUMMY_L2C_PROCESSOR}"
  echo "ASCIICONVERTER      = ${ASCIICONVERTER}"
  echo "MAKEOPTIONSFILE     = ${MAKEOPTIONSFILE}"
  echo "RM_command          = ${RM_command}"
  echo "RM_flags            = ${RM_flags}"
  echo ""
  echo "Argument values:"
  echo " 1: TESTNAME         = ${TESTNAME}"
  echo " 2: L1B_FILE         = ${L1B_FILE}"
  echo " 3: AMD_FILE         = ${AMD_FILE}"
  echo " 4: RBC_FILE         = ${RBC_FILE}"
  echo " 5: AUXPAR_FILE      = ${AUXPAR_FILE}"
  echo " 6: AUXCLM_FILE      = ${AUXCLM_FILE}"
  echo " 7: AUXCAL_FILE      = ${AUXCAL_FILE}"
  echo " 8: OPT_AUXMRC_FILE  = ${OPT_AUXMRC_FILE}"
  echo " 9: TESTOUTPUT       = ${TESTOUTPUT}"
  echo "10: OUTPUTFILE       = ${OUTPUTFILE}"
  echo "11: STARTDATETIME    = ${STARTDATETIME}"
  echo "12: STOPDATETIME     = ${STOPDATETIME}"
  echo "13: STDOUT_LOG_LEVEL = ${STDOUT_LOG_LEVEL}"
  echo "N_ARGS     = ${N_ARGS}"
  echo ""
  echo "aborting script"
  echo ""
  exit 1
