#!/usr/bin/env csh

##############################################################################
# Documentation:
#
# Install the L2BP by copying all needed tools, executables and datafiles
# to the selected install dir
#
##############################################################################
# Author:  J. de Kloe
# Modifications:
# J. de Kloe   11-Apr-2012 split from build_L2BP.sc
# J. de Kloe   31-Oct-2012 adapt to changed location of AuxClim files
# J. de Kloe   02-Apr-2014 add L2B_ee2bufr converter and new BUFR tables
#                          and update RBC file handling
# J. de Kloe   15-Apr-2014 added Scripts/run_L2B_ee2bufr.sc
# J. de Kloe   27-Feb-2015 rename the AUX_PAR_2B and delete the AUX_CFG file
# J. de Kloe   25-Jun-2015 rename BUFR tables, reorganise the script,
#                          add creation of EXAMPLE_TESTCASE_DIR
# J. de Kloe   09-Jun-2015 add a basic config file
# J. de Kloe   13-Aug-2015 rename BUFR tables again
# J. de Kloe   11-Sep-2015 rename config file
# J. de Kloe   24-Sep-2015 add a new example run script
# J. de Kloe   20-Jan-2016 add LIST files to template system
# J. de Kloe   08-Jun-2016 some minor clean-ups and renames
# J. de Kloe   09-Aug-2016 adapt to new AUX_CAL file name
# J. de Kloe   12-Aug-2016 merge 2 logfiles in run_test_3.sc
# J. de Kloe   15-Sep-2016 adapt to changed names of L2B BUFR tables
# J. de Kloe   08-Jun-2017 phase out run_L2BP.sc and run_L2B_ee2bufr.sc scripts
# J. de Kloe   15-Jun-2017 phase out L1B_ee2bufr and TestL1B_ee2bufr
# J. de Kloe   16-Jun-2017 update to changed template for joborder file
# J. de Kloe   07-Aug-2017 move some files to the other datapack
#
##############################################################################

echo "==============================="
echo "starting installation of L2BP"
echo "==============================="

# manual setting for debugging purposes
#set INSTALL_DIR = ../install

set INSTALL_DIR = $1
echo "arg(1) = INSTALL_DIR = "${INSTALL_DIR}

# define needed subdirs
set BIN_DIR = ${INSTALL_DIR}/bin
set TOOLS_DIR = ${INSTALL_DIR}/tools
set BUFR_TABLES_DIR = ${INSTALL_DIR}/BUFR_tables
set TLE_TEST_DIR = ${INSTALL_DIR}/TLE_testfiles
set GAUS_RBC_DIR = ${INSTALL_DIR}/Gaussian_RBC
set WORKING_DIR = ${INSTALL_DIR}/workingdir
set EXAMPLE_TESTCASE_DIR = ${WORKING_DIR}/example_testcase_1
set TEMPLATE_DIR = ${INSTALL_DIR}/templates
set CONFIG_DIR = ${INSTALL_DIR}/config

##############################################################################
# 1. check if the needed (sub)dirs exist, and if not create them.
##############################################################################

foreach NEEDED_DIR ( \
    ${INSTALL_DIR} \
    ${BIN_DIR} \
    ${TOOLS_DIR} \
    ${BUFR_TABLES_DIR} \
    ${TLE_TEST_DIR} \
    ${GAUS_RBC_DIR} \
    ${WORKING_DIR} \
    ${EXAMPLE_TESTCASE_DIR} \
    ${TEMPLATE_DIR} \
    ${CONFIG_DIR} \
	)
  
  if (-e "${NEEDED_DIR}") then
    echo "WARNING: ${NEEDED_DIR} already exists..."
  else
    echo "${NEEDED_DIR} dir does not yet exist..."
    # create the needed directory
    echo "creating ${NEEDED_DIR} directory ...."
    mkdir -p ${NEEDED_DIR} 
    # make this directory accessibale to other users as well 
    # remind that this does not set permissions correct if the above command
    # created multiple subdirectories...
    chmod a+rx ${NEEDED_DIR}
  endif
  
  echo "${NEEDED_DIR} dir ok"

end

##############################################################################
# 2. copy the executables to the bin dir
##############################################################################

#  BUFR_file_handling/L1B_ee2bufr

foreach PATH_AND_EXECUTABLE ( \
  main/L2B_processor \
  Scripts/L2B_ReportGenerator.py      \
  BUFR_file_handling/L2B_ee2bufr      \
  )
  
  if (!(-x ${PATH_AND_EXECUTABLE})) then
    echo "ERROR: executable permission is not set for ${PATH_AND_EXECUTABLE},"
    echo "or the file does not exist, or is not accessible ..."
    goto usage
  endif

  #EXECUTABLE=`echo ${PATH_AND_EXECUTABLE} | awk -F/ '{print $2}'`
  set EXECUTABLE_WO_PATH = ${PATH_AND_EXECUTABLE:t}

  set OVERWRITTEN = "FALSE"
  if (-e "${BIN_DIR}/${EXECUTABLE_WO_PATH}") then
    set OVERWRITTEN = "TRUE"
  endif
  
  cp -f ${PATH_AND_EXECUTABLE} ${BIN_DIR}

  # make this executable usable for all users on the system
  chmod a+rx ${BIN_DIR}/${EXECUTABLE_WO_PATH}

  if (${OVERWRITTEN} == "TRUE") then
    echo "WARNING: ${EXECUTABLE_WO_PATH} overwritten in ${BIN_DIR} directory"
  else
    echo "${EXECUTABLE_WO_PATH} copied to ${BIN_DIR} directory"
  endif

end

##############################################################################
# 3 copy other executables to the tools dir
##############################################################################

# The BUFR executables are not included in the list below because
# they are not intended for general use
#  BUFR_file_handling/L1B_ee2bufr      \
#  BUFR_file_handling/TestL1B_ee2bufr  \
#  BUFR_file_handling/L1B_bufr2ee      \

foreach PATH_AND_EXECUTABLE ( \
  Test/compare_result                 \
  Test/compare_result_hexdump         \
  Test/compare_result_reals           \
  Test/simplify_logging_lines         \
  AMD_file_handling/TestReadAMDdata   \
  AMD_file_handling/ConvertKnmiAscToAMD  \
  L1B_file_handling/TestReadL1Bdata      \
  L1B_geolocation_extraction/Extract_Geolocation     \
  L2BC_file_handling/TestReadL2BCdata                \
  L2BC_file_handling/TestWriteL2BCdata               \
  L2BC_file_handling/Write_L2BC_Text_Product         \
  L2B_AuxPar_file_handling/Test_Read_L2B_AuxPar_file \
  InputScreening/Test_Screening_L1B_Data             \
  InputScreening/Test_Screening_RBC_Data             \
  RayleighBrillouinProcessing/GenerateRBCdata        \
  RBC_FileHandling/TestReadRBCdata    \
  ThinLayer/TestReadJobOrderData      \
  Tools/difftool                      \
 ) \

  if (!(-x ${PATH_AND_EXECUTABLE})) then
    echo "ERROR: executable permission is not set for ${PATH_AND_EXECUTABLE},"
    echo "or the file does not exist, or is not accessible ..."
    goto usage
  endif

  #EXECUTABLE=`echo ${PATH_AND_EXECUTABLE} | awk -F/ '{print $2}'`
  set EXECUTABLE_WO_PATH = ${PATH_AND_EXECUTABLE:t}

  set OVERWRITTEN = "FALSE"
  if (-e "${TOOLS_DIR}/${EXECUTABLE_WO_PATH}") then
    set OVERWRITTEN = "TRUE"
  endif

  cp -fr ${PATH_AND_EXECUTABLE} ${TOOLS_DIR}

  # make this executable usable for all users on the system
  chmod a+rx ${TOOLS_DIR}/${EXECUTABLE_WO_PATH}

  if (${OVERWRITTEN} == "TRUE") then
    echo "WARNING: ${EXECUTABLE_WO_PATH} overwritten in ${TOOLS_DIR} directory"
  else
    echo "${EXECUTABLE_WO_PATH} copied to ${TOOLS_DIR} directory"
  endif

end

##############################################################################
# 4 make some symlinks in the bin dir, for alternative command names
##############################################################################

set CURRENT_DIR = `pwd`
cd ${BIN_DIR}

# LTB_Level2BProcMain mentioned in SUM
ln -sf L2B_processor LTB_Level2BProcMain

# RGC_RGProcMain specified in TaskTable
ln -sf L2B_ReportGenerator.py RGC_RGProcMain

cd ${CURRENT_DIR}

##############################################################################
# 5 Copy the BUFR tables to a sub-directory of the install dir
##############################################################################

foreach TEST_FILE ( \
  BUFR_tables/B0000000000098015001.TXT \
  BUFR_tables/D0000000000098015001.TXT \
  BUFR_tables/B0000000000000026000.TXT \
  BUFR_tables/D0000000000000026000.TXT \
 ) \

  if (!(-e "${TEST_FILE}")) then
    echo "ERROR: the ${TEST_FILE} file does not exist or is not accessible."
    echo "Something seems wrong with this installation..."
    goto usage
  endif

  set FILE_WITHOUT_PATH = ${TEST_FILE:t}

  set OVERWRITTEN = "FALSE"
  if (-e "${BUFR_TABLES_DIR}/${FILE_WITHOUT_PATH}") then
    set OVERWRITTEN = "TRUE"
  endif

  cp -f ${TEST_FILE} ${BUFR_TABLES_DIR}

  if (${OVERWRITTEN} == "TRUE") then
    echo "WARNING: ${FILE_WITHOUT_PATH} overwritten in ${BUFR_TABLES_DIR} sub-directory"
  else
    echo "${FILE_WITHOUT_PATH} copied to ${BUFR_TABLES_DIR} sub-directory"
  endif

end

# make bufr tables readable for all users on the system
chmod a+r ${BUFR_TABLES_DIR}/*


##############################################################################
# 6 Copy the datafiles needed for TLE testing to 
#   a sub-directory of the install dir
##############################################################################

# provide the data that we use for test 101 in main:
#
# dont use this one, since it is only provided by the
# L2BP_Release_*_datapack_*.tar.gz file which is not required
# for installation only
#set L1BDIR     = input_data/l1b_current_version/Test_TN3_1_0105
# in stead use this one:
set L1BDIR     = input_data/l1b_current_version_2nd_link/Test_TN3_1_0105
set AUXRBCDIR  = RayleighBrillouinProcessing
set AUXCLMDIR  = AuxClim_file_handling
set AUXCALDIR  = input_data/aux_cal

# Note that the provided RBC files are the TENTI ones
# so when used to process E2S results, no decent results should be expected...
# Note also that for use in the ChainOfProcessors testing sequence
# the Gaussian files are exported as well in a separate subdirectory
# called ../install/Gaussian_RBC below (in section 4.5)

foreach TEST_FILE ( \
  ${L1BDIR}/AE_TEST_ALD_U_N_1B_20101002T000000059_000084000_017071_0001.HDR \
  ${L1BDIR}/AE_TEST_ALD_U_N_1B_20101002T000000059_000084000_017071_0001.DBL \
  ${L1BDIR}/AE_OPER_AUX_MET_12_20041201T000000_20041201T003000_0001.HDR     \
  ${L1BDIR}/AE_OPER_AUX_MET_12_20041201T000000_20041201T003000_0001.DBL     \
  ${AUXRBCDIR}/AE_TEST_AUX_RBC_L2_20071003T123456_20081002T123456_0001.HDR  \
  ${AUXRBCDIR}/AE_TEST_AUX_RBC_L2_20071003T123456_20081002T123456_0001.DBL  \
  ${AUXCLMDIR}/AE_TEST_AUX_CLM_L2_20010312T123456_20110312T123456_0001.HDR \
  ${AUXCLMDIR}/AE_TEST_AUX_CLM_L2_20010312T123456_20110312T123456_0001.DBL \
  ${AUXCALDIR}/AE_TEST_AUX_CAL_L2_20101002T000000_20101002T002912_0001.DBL \
  ${AUXCALDIR}/AE_TEST_AUX_CAL_L2_20101002T000000_20101002T002912_0001.HDR \
  ThinLayer/AE_TEST_AUX_PAR_2B_20050101T000000_99991231T235959_0000.EEF \
  ThinLayer/order.5.xml                      \
  ThinLayer/JobOrder.90001.xml               \
  ThinLayer/TaskTable.AE_L1B_L2B_WIND.xml    \
  ThinLayer/WorkstationConfigurationFile.xml \
 ) \

  if (!(-e "${TEST_FILE}")) then
    echo "ERROR: the ${TEST_FILE} file does not exist or is not accessible."
    echo "Something seems wrong with this installation..."
    goto usage
  endif

  set FILE_WITHOUT_PATH = ${TEST_FILE:t}

  set OVERWRITTEN = "FALSE"
  if (-e "${TLE_TEST_DIR}/${FILE_WITHOUT_PATH}") then
    set OVERWRITTEN = "TRUE"
  endif

  cp -f ${TEST_FILE} ${TLE_TEST_DIR}

  if (${OVERWRITTEN} == "TRUE") then
    echo "WARNING: ${FILE_WITHOUT_PATH} overwritten in ${TLE_TEST_DIR} sub-directory"
  else
    echo "${FILE_WITHOUT_PATH} copied to ${TLE_TEST_DIR} sub-directory"
  endif

end

# copy the AUX_MET files to a differen name, to allow the TLE to use them
# since with the original date-time stamps they don't match with the date-time
# stamps of the provided L1B files, and no L2B files will be generated.
set AUX_MET_BASE1  = AE_OPER_AUX_MET_12_20041201T000000_20041201T003000_0001
set AUX_MET_BASE2  = AE_TEST_AUX_MET_12_20041201T000000_20171231T003000_0001

cp -f ${TLE_TEST_DIR}/${AUX_MET_BASE1}.DBL ${TLE_TEST_DIR}/${AUX_MET_BASE2}.DBL
#cp -f ${TLE_TEST_DIR}/${AUX_MET_BASE1}.HDR ${TLE_TEST_DIR}/${AUX_MET_BASE2}.HDR

# adapt the Validity_Stop value of the AUX_MET HDR file
# this is the value used by the TLE to determine the start/stop times for
# this file in the JobOrder file it generates. The DBL file has no FH part
# so does not need to be adapted.
set PATTERN = "<Validity_Stop>UTC=2004-12-01T00:30:00<\/Validity_Stop>"
set REPLACE = "<Validity_Stop>UTC=2017-12-31T00:30:00<\/Validity_Stop>"

if (-e "${TLE_TEST_DIR}/${AUX_MET_BASE2}.HDR") then
   rm -f ${TLE_TEST_DIR}/${AUX_MET_BASE2}.HDR
endif
cat ${TLE_TEST_DIR}/${AUX_MET_BASE1}.HDR | \
   sed -e "s/${PATTERN}/${REPLACE}/g" > ${TLE_TEST_DIR}/${AUX_MET_BASE2}.HDR

# ditto for the RBC files
set AUX_RBC_BASE1  = AE_TEST_AUX_RBC_L2_20071003T123456_20081002T123456_0001
set AUX_RBC_BASE2  = AE_TEST_AUX_RBC_L2_20071003T123456_20171002T123456_0001

if (-e "${TLE_TEST_DIR}/${AUX_RBC_BASE2}.DBL") then
   rm -f ${TLE_TEST_DIR}/${AUX_RBC_BASE2}.DBL
endif
cp -f ${TLE_TEST_DIR}/${AUX_RBC_BASE1}.DBL ${TLE_TEST_DIR}/${AUX_RBC_BASE2}.DBL
#cp -f ${TLE_TEST_DIR}/${AUX_RBC_BASE1}.HDR ${TLE_TEST_DIR}/${AUX_RBC_BASE2}.HDR

# adapt the Validity_Stop value of the AUX_RBC HDR file
# this is the value used by the TLE to determine the start/stop times for
# this file in the JobOrder file it generates. The DBL file has no FH part
# so does not need to be adapted.
set PATTERN = "<Validity_Stop>UTC=2008-10-02T12:34:56<\/Validity_Stop>"
set REPLACE = "<Validity_Stop>UTC=2017-10-02T12:34:56<\/Validity_Stop>"

if (-e "${TLE_TEST_DIR}/${AUX_RBC_BASE2}.HDR") then
   rm -f ${TLE_TEST_DIR}/${AUX_RBC_BASE2}.HDR
endif
cat ${TLE_TEST_DIR}/${AUX_RBC_BASE1}.HDR | \
   sed -e "s/${PATTERN}/${REPLACE}/g" > ${TLE_TEST_DIR}/${AUX_RBC_BASE2}.HDR

# make these test datafiles readable for all users on the system
chmod a+r ${TLE_TEST_DIR}/*

##############################################################################
# 7 Copy the Gaus model RBC file to a sub-directory of the install dir
##############################################################################

foreach TEST_FILE ( \
  ${AUXRBCDIR}/AE_TEST_AUX_RBC_L2_20071026T123456_20081025T123456_0001.DBL \
  ${AUXRBCDIR}/AE_TEST_AUX_RBC_L2_20071026T123456_20081025T123456_0001.HDR \
 ) \

  if (!(-e "${TEST_FILE}")) then
    echo "ERROR: the ${TEST_FILE} file does not exist or is not accessible."
    echo "Something seems wrong with this installation..."
    goto usage
  endif

  set FILE_WITHOUT_PATH = ${TEST_FILE:t}

  set OVERWRITTEN = "FALSE"
  if (-e "${GAUS_RBC_DIR}/${FILE_WITHOUT_PATH}") then
    set OVERWRITTEN = "TRUE"
  endif

  cp -f ${TEST_FILE} ${GAUS_RBC_DIR}

  if (${OVERWRITTEN} == "TRUE") then
    echo "WARNING: ${FILE_WITHOUT_PATH} overwritten in ${GAUS_RBC_DIR} sub-directory"
  else
    echo "${FILE_WITHOUT_PATH} copied to ${GAUS_RBC_DIR} sub-directory"
  endif

end

# make these datafiles readable for all users on the system
chmod a+r ${GAUS_RBC_DIR}/*

##############################################################################
# 9. construct a testcase below the working dir
##############################################################################

# copy the JobOrder templates to the template dir
cp templates/JobOrder.template_l2b_processor_only.xml ${TEMPLATE_DIR}
cp templates/JobOrder.template_l2b_processor_and_repgen.xml ${TEMPLATE_DIR}
cp templates/JobOrder.template_l2b_processor_and_l2b_ee2bufr_and_repgen.xml ${TEMPLATE_DIR}
cp templates/JobOrder.template_input_section.xml ${TEMPLATE_DIR}

set CURRENT_DIR = `pwd`
cd ${EXAMPLE_TESTCASE_DIR}

# we need to modify the joborder template to have the proper pathnames and files etc.
# these are the 10 values used (for now) to define the JobOrder
set VAL_STDOUT_LOG_LEVEL   = PROGRESS
set VAL_STDERR_LOG_LEVEL   = NOOP
#  Warning: NOOP is a non-standard level to prevent duplicate log messages
#  on the console while testing.
set VAL_JO_STARTDATETIME   = 20011002_000000000000
set VAL_JO_ENDDATETIME     = 20171002_000441000000
set VAL_JO_L1BFILENAME     = AE_TEST_ALD_U_N_1B_20101002T000000059_000084000_017071_0001
set VAL_JO_AUXMETFILE      = ${AUX_MET_BASE2}
set VAL_JO_AUXRBCFILE      = ${AUX_RBC_BASE2}
set VAL_JO_AUXCLMFILE      = AE_TEST_AUX_CLM_L2_20010312T123456_20110312T123456_0001
set VAL_JO_AUXCALFILE      = AE_TEST_AUX_CAL_L2_20101002T000000_20101002T002912_0001
set VAL_JO_L2BAUXPAR       = AE_TEST_AUX_PAR_2B_20050101T000000_99991231T235959_0000.EEF
set VAL_JO_L2B_LOGFILENAME = l2b_logfile.log
set VAL_JO_L2B_PRODUCT_FILENAME = AE_TEST_ALD_U_N_2B_20101002T000000_20101002T000136_0001
set VAL_JO_N_INPUT_FILES   = 6

# note, these test joborder files do not yet use additional extra
# optional inputs, so there is no need to replace the
# JO_PLACEHOLDER_FOR_OPTIONAL_INPUT_FILES tag with real content

set TESTNAME_1 = 'run_l2b_processor_only'
set TESTNAME_2 = 'run_l2b_processor_and_report_generator'
set TESTNAME_3 = 'run_l2b_processor_l2b_ee2bufr_and_report_generator'
set JOBORDERTEMPLATEFILE_1 = JobOrder.template_l2b_processor_only.xml
set JOBORDERTEMPLATEFILE_2 = JobOrder.template_l2b_processor_and_repgen.xml
set JOBORDERTEMPLATEFILE_3 = JobOrder.template_l2b_processor_and_l2b_ee2bufr_and_repgen.xml
set JOBORDER_INPUTSECTION_TEMPLATEFILE = JobOrder.template_input_section.xml
set JOBORDER_1           = JobOrder.${TESTNAME_1}.xml
set JOBORDER_2           = JobOrder.${TESTNAME_2}.xml
set JOBORDER_3           = JobOrder.${TESTNAME_3}.xml
# not used: set VAL_JO_LISTNAME_1 = ${TESTNAME_1}.LIST
set VAL_JO_LISTNAME_2 = ${TESTNAME_2}.LIST
set VAL_JO_LISTNAME_3 = ${TESTNAME_3}.LIST

# create symlinks to the needed datafiles
foreach TEST_FILE ( \
  ${VAL_JO_L1BFILENAME}.HDR ${VAL_JO_L1BFILENAME}.DBL \
  ${VAL_JO_AUXMETFILE}.HDR  ${VAL_JO_AUXMETFILE}.DBL  \
  ${VAL_JO_AUXRBCFILE}.HDR  ${VAL_JO_AUXRBCFILE}.DBL  \
  ${VAL_JO_AUXCLMFILE}.HDR  ${VAL_JO_AUXCLMFILE}.DBL \
  ${VAL_JO_AUXCALFILE}.HDR  ${VAL_JO_AUXCALFILE}.DBL \
  ${VAL_JO_L2BAUXPAR} \
 )
  set OVERWRITTEN = "FALSE"
  if (-e "${TEST_FILE}") then
    set OVERWRITTEN = "TRUE"
  endif
  
  ln -fs ../../TLE_testfiles/${TEST_FILE} ${TEST_FILE}

  if (${OVERWRITTEN} == "TRUE") then
    echo "WARNING: redefined symbolic link ${TEST_FILE} in ${EXAMPLE_TESTCASE_DIR} sub-directory"
  else
    echo "created symbolic link ${TEST_FILE} in ${EXAMPLE_TESTCASE_DIR} sub-directory"
  endif

  end

cd ${CURRENT_DIR}

echo "Creating JobOrder file: ${EXAMPLE_TESTCASE_DIR}/${JOBORDER_1}"
\rm -f ${EXAMPLE_TESTCASE_DIR}/${JOBORDER_1}

cat ${TEMPLATE_DIR}/${JOBORDERTEMPLATEFILE_1} | \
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
      sed -e "s/JO_N_INPUT_FILES/${VAL_JO_N_INPUT_FILES}/g" > ${EXAMPLE_TESTCASE_DIR}/${JOBORDER_1}

echo "Creating JobOrder file: ${EXAMPLE_TESTCASE_DIR}/${JOBORDER_2}"
\rm -f ${EXAMPLE_TESTCASE_DIR}/${JOBORDER_2}

cat ${TEMPLATE_DIR}/${JOBORDERTEMPLATEFILE_2} | \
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
      sed -e "s/JO_LOGFILENAME/${VAL_JO_L2B_LOGFILENAME}/g"  | \
      sed -e "s/JO_LISTNAME/${VAL_JO_LISTNAME_2}/g" > ${EXAMPLE_TESTCASE_DIR}/${JOBORDER_2}

echo "Creating JobOrder file: ${EXAMPLE_TESTCASE_DIR}/${JOBORDER_3}"
\rm -f ${EXAMPLE_TESTCASE_DIR}/${JOBORDER_3}

cat ${TEMPLATE_DIR}/${JOBORDERTEMPLATEFILE_3} | \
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
      sed -e "s/JO_L2B_PRODUCT_FILENAME/${VAL_JO_L2B_PRODUCT_FILENAME}/g" | \
      sed -e "s/JO_LOGFILENAME/${VAL_JO_L2B_LOGFILENAME}/g"  | \
      sed -e "s/JO_LISTNAME/${VAL_JO_LISTNAME_3}/g" > ${EXAMPLE_TESTCASE_DIR}/${JOBORDER_3}
      
# finally add a little shell script to launch each test
set TESTSCRIPT_1 = ${EXAMPLE_TESTCASE_DIR}/run_test_1.sc
set TESTSCRIPT_2 = ${EXAMPLE_TESTCASE_DIR}/run_test_2.sc
set TESTSCRIPT_3 = ${EXAMPLE_TESTCASE_DIR}/run_test_3.sc

# create a script to only run the L2BP
echo "creating example runscript: ${TESTSCRIPT_1}"
\rm -f ${TESTSCRIPT_1}
echo "#\!/bin/bash" > ${TESTSCRIPT_1}
echo "../../bin/L2B_processor ${JOBORDER_1}" >> ${TESTSCRIPT_1}
echo "echo test 1 finished" >> ${TESTSCRIPT_1}
chmod u+x ${TESTSCRIPT_1}

# create a script that runs the L2BP and the report generator
echo "creating example runscript: ${TESTSCRIPT_2}"
\rm -f ${TESTSCRIPT_2}
echo "#\!/bin/bash" > ${TESTSCRIPT_2}
echo "../../bin/L2B_processor ${JOBORDER_2} > ${VAL_JO_L2B_LOGFILENAME}" >> ${TESTSCRIPT_2}
echo "../../bin/L2B_ReportGenerator.py ${JOBORDER_2}" >> ${TESTSCRIPT_2}
echo "echo test 2 finished" >> ${TESTSCRIPT_2}
chmod u+x ${TESTSCRIPT_2}

# create a script that runs the L2BP, the L2B_ee2bufr tool,
# and the report generator
echo "creating example runscript: ${TESTSCRIPT_3}"
\rm -f ${TESTSCRIPT_3}
echo "#\!/bin/bash" > ${TESTSCRIPT_3}
echo "export BUFR_TABLES=../../BUFR_tables/" >> ${TESTSCRIPT_3}
echo "../../bin/L2B_processor ${JOBORDER_3} > ${VAL_JO_L2B_LOGFILENAME}" >> ${TESTSCRIPT_3}
echo "../../bin/L2B_ee2bufr ${JOBORDER_3} >> ${VAL_JO_L2B_LOGFILENAME}" >> ${TESTSCRIPT_3}
echo "../../bin/L2B_ReportGenerator.py ${JOBORDER_3}" >> ${TESTSCRIPT_3}
echo "echo test 3 finished" >> ${TESTSCRIPT_3}
chmod u+x ${TESTSCRIPT_3}

##############################################################################
# 9. copy the Processor_Configuration.xml file to the config dir
##############################################################################

foreach CONFIG_FILE ( \
    ThinLayer/Processor_Configuration_IPF2B_L1B_L2B.xml \
    ) \

  if (!(-e "${CONFIG_FILE}")) then
    echo "ERROR: the ${CONFIG_FILE} file does not exist or is not accessible."
    echo "Something seems wrong with this installation..."
    goto usage
  endif

  set FILE_WITHOUT_PATH = ${CONFIG_FILE:t}

  set OVERWRITTEN = "FALSE"
  if (-e "${CONFIG_DIR}/${FILE_WITHOUT_PATH}") then
    set OVERWRITTEN = "TRUE"
  endif

  cp ${CONFIG_FILE} ${CONFIG_DIR}

  if (${OVERWRITTEN} == "TRUE") then
    echo "WARNING: ${FILE_WITHOUT_PATH} overwritten in ${CONFIG_DIR} sub-directory"
  else
    echo "${FILE_WITHOUT_PATH} copied to ${CONFIG_DIR} sub-directory"
  endif

end


##############################################################################
# 10. print on "installation succeeded" message
##############################################################################

echo "==============================="
echo "software installed successfully"
echo "==============================="

# end of this script in case everything is ok
exit

##############################################################################
# 11. usage text to be printed in case of problems
##############################################################################
usage:
  echo "usage:"
  echo "install_L2BP.sc [INSTALL_DIR]"
  echo ""
  echo " but you called it like this: "
  echo ""
  echo "install_L2BP.sc "${argv}
  echo ""
  echo " *** aborting script ***"

  exit 1
