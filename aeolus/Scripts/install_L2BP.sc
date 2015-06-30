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
#
##############################################################################

echo "==============================="
echo "starting installation of L2BP"
echo "==============================="


set INSTALL_DIR = ../
set INSTALL_DIR = $1

#echo "arg(1) = INSTALL_DIR = "${INSTALL_DIR}

##############################################################################
# 1c. check if the install dir exists, and if not create it.
##############################################################################

if (-e "${INSTALL_DIR}") then
  echo "WARNING: install dir already exists..."
else
  echo "install dir does not yet exist..."
  # create the install directory, with any parents if needed
  echo "creating installation directory for L2BP...."
  mkdir -p ${INSTALL_DIR} 
  # make this directory accessibale to other users as well 
  # remind that this does not set permissions correct if the above command
  # created multiple subdirectories...
  chmod a+rx ${INSTALL_DIR}
endif

echo "install dir ok"

##############################################################################
# 1c.1. check if the install/BUFR_tables sub-dir exists, and if not create it.
##############################################################################
set BUFR_TABLES_DIR = ${INSTALL_DIR}/BUFR_tables
if (-e "${BUFR_TABLES_DIR}") then
  echo "WARNING: install/BUFR_tables sub-dir already exists..."
else
  echo "install/BUFR_tables sub-dir does not yet exist..."
  # create the install BUFR_tables sub-directory
  echo "creating installation directory for L1B ee2bufr BUFR tables...."
  mkdir ${BUFR_TABLES_DIR} 
  # make this directory accessibale to other users as well 
  chmod a+rx ${BUFR_TABLES_DIR}
endif

echo "install/BUFR_tables sub-dir ok"

##############################################################################
# 1c.2. check if the install/TLE_testfiles/ sub-dir exists, if not create it.
##############################################################################
set TLE_TEST_DIR = ${INSTALL_DIR}/TLE_testfiles
if (-e "${TLE_TEST_DIR}") then
  echo "WARNING: install/TLE_testfiles sub-dir already exists..."
else
  echo "install/TLE_testfiles sub-dir does not yet exist..."
  # create the install/TLE_testfiles sub-directory
  echo "creating installation directory for TLE test files ...."
  mkdir -p ${TLE_TEST_DIR} 
  # make this directory accessibale to other users as well 
  chmod a+rx ${TLE_TEST_DIR}
endif

echo "install/TLE_testfiles sub-dir ok"

##############################################################################
# 1c.3. check if the install/Gaussian_RBC/ sub-dir exists, if not create it.
##############################################################################
set GAUS_RBC_DIR = ${INSTALL_DIR}/Gaussian_RBC
if (-e "${GAUS_RBC_DIR}") then
  echo "WARNING: install/Gaussian_RBC sub-dir already exists..."
else
  echo "install/Gaussian_RBC sub-dir does not yet exist..."
  # create the install/Gaussian_RBC sub-directory
  echo "creating installation directory for TLE test files ...."
  mkdir -p ${GAUS_RBC_DIR} 
  # make this directory accessibale to other users as well 
  chmod a+rx ${GAUS_RBC_DIR}
endif

echo "install/Gaussian_RBC sub-dir ok"

##############################################################################
# 4. copy the executable to the install dir
##############################################################################

set EXECUTABLE = L2B_processor
if (!(-x main/${EXECUTABLE})) then
  echo "ERROR: executable main/${EXECUTABLE} is not executable,"
  echo "does not exist, or is not accessible ..."
  goto usage
endif

set OVERWRITTEN = "FALSE"
if (-e "${INSTALL_DIR}/${EXECUTABLE}") then
  set OVERWRITTEN = "TRUE"
endif

cp -f main/${EXECUTABLE} ${INSTALL_DIR}

# make this executable usable for all users on the system
chmod a+rx ${INSTALL_DIR}/${EXECUTABLE}

if (${OVERWRITTEN} == "TRUE") then
  echo "WARNING: main program ${EXECUTABLE} overwritten in install directory"
else
  echo "main program copied to install directory"
endif

##############################################################################
# 4.1 copy other executables to the install dir
##############################################################################

# The BUFR executables are not included in the list below because
# they are not intended for general use
#  BUFR_file_handling/L1B_ee2bufr      \
#  BUFR_file_handling/TestL1B_ee2bufr  \
#  BUFR_file_handling/L1B_bufr2ee      \

foreach PATH_AND_EXECUTABLE ( \
  Scripts/L2B_ReportGenerator.py      \
  Scripts/run_L2BP.sc                 \
  Scripts/run_L2B_ee2bufr.sc          \
  Test/compare_result                 \
  Test/compare_result_hexdump         \
  Test/compare_result_reals           \
  Test/simplify_logging_lines         \
  AMD_file_handling/TestReadAMDdata   \
  AMD_file_handling/ConvertKnmiAscToAMD  \
  BUFR_file_handling/L1B_ee2bufr         \
  BUFR_file_handling/L2B_ee2bufr         \
  BUFR_file_handling/TestL1B_ee2bufr     \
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
    echo "ERROR: executable ${PATH_AND_EXECUTABLE} is not executable,"
    echo "does not exist, or is not accessible ..."
    goto usage
  endif

  #EXECUTABLE=`echo ${PATH_AND_EXECUTABLE} | awk -F/ '{print $2}'`
  set EXECUTABLE_WO_PATH = ${PATH_AND_EXECUTABLE:t}

  set OVERWRITTEN = "FALSE"
  if (-e "${INSTALL_DIR}/${EXECUTABLE_WO_PATH}") then
    set OVERWRITTEN = "TRUE"
  endif

  cp -fr ${PATH_AND_EXECUTABLE} ${INSTALL_DIR}

  # make this executable usable for all users on the system
  chmod a+rx ${INSTALL_DIR}/${EXECUTABLE_WO_PATH}

  if (${OVERWRITTEN} == "TRUE") then
    echo "WARNING: ${EXECUTABLE_WO_PATH} overwritten in install directory"
  else
    echo "${EXECUTABLE_WO_PATH} copied to install directory"
  endif

end

##############################################################################
# 4.2 make some symlinks in the install dir, for alternative command names
##############################################################################

set CURRENT_DIR = `pwd`
cd ${INSTALL_DIR}

# LTB_Level2BProcMain mentioned in SUM
ln -sf L2B_processor LTB_Level2BProcMain

# RGC_RGProcMain specified in TaskTable
ln -sf L2B_ReportGenerator.py RGC_RGProcMain
cd ${CURRENT_DIR}

##############################################################################
# 4.3 Copy the BUFR tables to a sub-directory of the install dir
##############################################################################

foreach TEST_FILE ( \
  BUFR_tables/B0000000000098015001.TXT \
  BUFR_tables/D0000000000098015001.TXT \
  BUFR_tables/B0000000000098015002.TXT \
  BUFR_tables/D0000000000098015002.TXT \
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
    echo "WARNING: ${FILE_WITHOUT_PATH} overwritten in install/BUFR_tables sub-directory"
  else
    echo "${FILE_WITHOUT_PATH} copied to install/BUFR_tables sub-directory"
  endif

end

# make bufr tables readable for all users on the system
chmod a+r ${BUFR_TABLES_DIR}/*


##############################################################################
# 4.4 Copy the datafiles needed for TLE testing to 
#     a sub-directory of the install dir
##############################################################################

# provide the data that we use for test 101 in main:
set L1BDIR     = input_data/l1b_current_version/Test_TN3_1_0105
set AUXRBCDIR  = RayleighBrillouinProcessing
set AUXCLMDIR  = AuxClim_file_handling
set AUXCALDIR  = input_data/aux_cal_l2_20090626_L2AP_Runtime_2_05

# Note that the provided RBC files are the TENTI ones
# so when used to process E2S results, no decent results should be expected...
# Note also that for use in the ChainOfProcessors testing sequence
# the Gaussian files are exported as well in a separate subdirectory
# called ../install/Gaussian_RBC below (in section 4.5)

foreach TEST_FILE ( \
  ${L1BDIR}/AE_TEST_ALD_U_N_1B_20101002T000000059_000084000_017071_0001.HDR \
  ${L1BDIR}/AE_TEST_ALD_U_N_1B_20101002T000000059_000084000_017071_0001.DBL \
  ${L1BDIR}/AE_TEST_AUX_MET_12_20041201T000000_20041201T003000_0001.HDR     \
  ${L1BDIR}/AE_TEST_AUX_MET_12_20041201T000000_20041201T003000_0001.DBL     \
  ${AUXRBCDIR}/AE_TEST_AUX_RBC_L2_20071003T123456_20081002T123456_0001.HDR  \
  ${AUXRBCDIR}/AE_TEST_AUX_RBC_L2_20071003T123456_20081002T123456_0001.DBL  \
  ${AUXCLMDIR}/AE_TEST_AUX_CLM_L2_20010312T123456_20110312T123456_0001.HDR \
  ${AUXCLMDIR}/AE_TEST_AUX_CLM_L2_20010312T123456_20110312T123456_0001.DBL \
  ${AUXCALDIR}/AE_TEST_AUX_CAL_L2_20071002T000000_20171002T000000_0001.DBL \
  ${AUXCALDIR}/AE_TEST_AUX_CAL_L2_20071002T000000_20171002T000000_0001.HDR \
  ThinLayer/AE_TEST_AUX_PAR_2B_20050101T000000_99991231T235999_0000.EEF \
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
    echo "WARNING: ${FILE_WITHOUT_PATH} overwritten in install/TLE_testfiles sub-directory"
  else
    echo "${FILE_WITHOUT_PATH} copied to install/TLE_testfiles sub-directory"
  endif

end

#  ${L1BDIR}/AE_TEST_AUX_MET_12_20041201T000000_20041201T003000_0001.HDR
#  ${L1BDIR}/AE_TEST_AUX_MET_12_20041201T000000_20041201T003000_0001.DBL

# copy the AUX_MET files to a differen name, to allow the TLE to use them
# since with the original date-time stamps they don't match with the date-time
# stamps of the provided L1B files, and no L2B files will be generated.
set AUX_MET_BASE1  = AE_TEST_AUX_MET_12_20041201T000000_20041201T003000_0001
set AUX_MET_BASE2  = AE_TEST_AUX_MET_12_20041201T000000_20171231T003000_0001

cp -f ${TLE_TEST_DIR}/${AUX_MET_BASE1}.DBL ${TLE_TEST_DIR}/${AUX_MET_BASE2}.DBL
#cp -f ${TLE_TEST_DIR}/${AUX_MET_BASE1}.HDR ${TLE_TEST_DIR}/${AUX_MET_BASE2}.HDR

# adapt the Validity_Stop value of the AUX_MET HDR file
# this is the value used by the TLE to determine the start/stop times for
# this file in the JobOrder file it generates. The DBL file has no FH part
# so does not need to be adapted.
set PATTERN = "<Validity_Stop>UTC=2004-12-01T00:30:00<\/Validity_Stop>"
set REPLACE = "<Validity_Stop>UTC=2017-12-31T00:30:00<\/Validity_Stop>"
cat ${TLE_TEST_DIR}/${AUX_MET_BASE1}.HDR | \
   sed -e "s/${PATTERN}/${REPLACE}/g" > ${TLE_TEST_DIR}/${AUX_MET_BASE2}.HDR

# ditto for the RBC files
# ${AUXRBCDIR}/AE_TEST_AUX_RBC_L2_20071003T123456_20081002T123456_0001.HDR
# ${AUXRBCDIR}/AE_TEST_AUX_RBC_L2_20071003T123456_20081002T123456_0001.DBL
set AUX_RBC_BASE1  = AE_TEST_AUX_RBC_L2_20071003T123456_20081002T123456_0001
set AUX_RBC_BASE2  = AE_TEST_AUX_RBC_L2_20071003T123456_20171002T123456_0001

cp -f ${TLE_TEST_DIR}/${AUX_RBC_BASE1}.DBL ${TLE_TEST_DIR}/${AUX_RBC_BASE2}.DBL
#cp -f ${TLE_TEST_DIR}/${AUX_RBC_BASE1}.HDR ${TLE_TEST_DIR}/${AUX_RBC_BASE2}.HDR

# adapt the Validity_Stop value of the AUX_MET HDR file
# this is the value used by the TLE to determine the start/stop times for
# this file in the JobOrder file it generates. The DBL file has no FH part
# so does not need to be adapted.
set PATTERN = "<Validity_Stop>UTC=2008-10-02T12:34:56<\/Validity_Stop>"
set REPLACE = "<Validity_Stop>UTC=2017-10-02T12:34:56<\/Validity_Stop>"
cat ${TLE_TEST_DIR}/${AUX_RBC_BASE1}.HDR | \
   sed -e "s/${PATTERN}/${REPLACE}/g" > ${TLE_TEST_DIR}/${AUX_RBC_BASE2}.HDR

# make these test datafiles readable for all users on the system
chmod a+r ${TLE_TEST_DIR}/*

##############################################################################
# 4.5 Copy the Gaus model RBC file to a sub-directory of the install dir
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
    echo "WARNING: ${FILE_WITHOUT_PATH} overwritten in install/Gaussian_RBC sub-directory"
  else
    echo "${FILE_WITHOUT_PATH} copied to install/Gaussian_RBC sub-directory"
  endif

end

# make these datafiles readable for all users on the system
chmod a+r ${GAUS_RBC_DIR}/*

##############################################################################
# 6. print on "installation succeeded" message
##############################################################################

echo "==============================="
echo "software installed successfully"
echo "==============================="

# end of this script in case everything is ok
exit

##############################################################################
# usage text to be printed in case of problems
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
