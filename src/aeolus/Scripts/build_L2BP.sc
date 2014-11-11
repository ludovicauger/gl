#!/usr/bin/env csh

##############################################################################
# Documentation:
#
# This script automatically builds the full  L2BP
# and all test programs coming with it.
# It also installs all needed tools and datafiles to the install directory.

# The user doing the install should provide the following
# commandline inputs:
# 1. dir in which the source code can be found
# 2. dir in which the binary L2B_Processor should be installed
# 3. dir in which the ee_cfi_software can be found
# 4. dir in which the libxml2 library can be found
# 5. full path and filename of the binary datapack
# 6. full path and filename of the installtest datapack
#
# all path names should be given as full paths, not relative
#
# Note: Directory3 ($EECFIDIR) must end with "/" !!
#
# This script will then:
# 1. compile the software
# 2. copy the main program and all tools to the install/ directory
# 3  copy the BUFR tables needed to run the ee2bufr tool to the
#    install/BUFR_tables directory
# 4. copy all data files needed to test the software in the ThinLayerEmulator
#    using the provided order.5.xml test file, to the install/TLE_testfiles/ 
#    directory 
# 5. run the automated test suite, and report on the results
#

# Example:
# $SOURCEDIR/Scripts/build_L2BP.sc \
#        $SOURCEDIR $INSTALDIR $EECFIDIR $EE_XML_DIR $DATAPACKFILE $INSTALLTESTFILE
# 
# or with variables expanded:
# ./Scripts/build_L2BP.sc 
#   /nobackup/users/kloedej/temp_ectrans/dat_CY30R1_solstice/aeolus/  \
#   /nobackup/users/kloedej/temp_ectrans/dat_CY30R1_solstice/install/ \
#   /nobackup/users/kloedej/versiebeheer/adm/L2B_processor/ee_cfi_software_4.2/ \
#   /nobackup/users/kloedej/versiebeheer/adm/L2B_processor/ee_cfi_software_4.2/aux_tools/libxml \
#   /nobackup/users/kloedej/temp_ectrans/L2BP_Release_2_00_datapack_20121031.tar.gz \
#   /nobackup/users/kloedej/temp_ectrans/L2BP_Release_2_00_installtest_20121031.tar.gz
#
# This call may ofcourse be stored in a little script for convenience of the usr,
# for an example, see the file:   ./Scripts/build_L2BP.KNMI.sc

# Optionally, building the software without the ee_cfi is possible.
# in this case, the 3rd and 4th commandline option should be
# set to "dontuse". This is especially usefull when the gfortran compiler
# has to be used, which currently seems incompatible with the ee_cfi library.

# commandline inputs:
# 1. dir in which the source code can be found
# 2. dir in which the binary L2B_Processor should be installed
# 3. set to "dontuse"
# 4. set to "dontuse"
# 5. full path and filename of the binary datapack
# 6. full path and filename of the installtest datapack
#
##############################################################################
# Author:  J. de Kloe
#
# Modifications:
# J. de Kloe   27-Jun-2006 initial version
# D. Tan       29-Jun-2006 Cater for cases where "." is not in PATH, second search for libxml2.a
# D. Tan       21-Jul-2006 Comment out second make
# D. Tan       08-Dec-2006 Copy other executables to $INSTALDIR, plus symlinks
# D. Tan       25-Jan-2007 Add L1B EE2BUFR executables
# J. de Kloe   13-Feb-2007 remove a csh incompatibility between linux/unix
# D. Tan       16-Feb-2007 Add L1B EE2BUFR compiled Bufr tables in a sub-dir
# D. Tan       28-Mar-2007 Copy TestWriteL2BCdata to $INSTALDIR
# J. de Kloe   18-Apr-2007 added some code to circumvent the error that
#                          always occurred with the libxml2.a testing
# J. de Kloe   10-May-2007 added some code to create a install/TLE_testfiles/ 
#                          directory, holding all files needed to test the 
#                          software with the ThinLayerEmulator using 
#                          the provided order.5.xml test file.
# J. de Kloe   04-Jun-2007 enabled overwriting files in the install dir
#                          and added checks to warn if this occurs
# J. de Kloe   13-Jun-2007 added new L1B testfile to the TLE test files
# D. Tan       22-Oct-2007 new RBC dates in filename
# J. de Kloe   28-Jan-2008 added ConvertKnmiAscToAMD to tools copied to the
#                          build directory added possibility to use simple_xml
#                          in stead of ee_cfi and updated the usage 
#                          description above
# J. de Kloe   28-May-2008 Updates for use of Bufr library 000351 and
#                          Chain_of_Processors
# D. Tan       29-May-2008 Change two symlinks
# D. Tan       25-Jun-2008 Fix 2 references to GAUS_RBC_DIR.
# J. de Kloe   04-Aug-2009 adapt the text on expected errors during the test run
# J. de Kloe   14-Sep-2009 adapt warning message the occurrence of stop and
#                          ignored issued by make
# J. de Kloe   04-Dec-2009 add creation and removal of signalling file
#                          Scripts/running_build_script
# J. de Kloe   04-Dec-2009 changed the L1B,AMD files copied to the 
#                          install/TLE_testfiles directory (now the files 
#                          used for test 101 in main are copied)
# J. de Kloe   20-May-2011 abort and issue an error in case of failure
#                          of the datapack installation
# J. de Kloe   23-May-2011 update list of expected STOP warnings
# J. de Kloe   24-May-2011 allow error to be printed in case datapack
#                          installation fails
# J. de Kloe   21-Jul-2011 add Extract_Geolocation to the set of tools
#                          to be copied to the install directory
# J. de Kloe   08-Sep-2011 cleanup comment near BUFR_tables copying code
#                          a libxml2 related bugfix, and correct a few datafiles
# J. de Kloe   08-Sep-2011 add handling of missing test results, and add a
#                          comment on the bugreport filed on the 'od' error
# J. de Kloe   16-Nov-2011 change L1B filenames to the ones in the new datapack
# J. de Kloe   11-Apr-2012 moved install functionality to a separate script
# J. de Kloe   04-May-2012 move 2 use_ scripts to the Scripts dir
# J. de Kloe   06-Nov-2012 add handling for the installtest datapack
#
##############################################################################

# create a little zero byte file to signal we are using this script
touch Scripts/running_build_script

##############################################################################
# 1.  inspect the given commandline inputs
##############################################################################

set SOURCE_DIR      = $1
set INSTALL_DIR     = $2
set EECFI_DIR       = $3
set EE_XML_DIR      = $4
set DATAPACK        = $5
set INSTALLTESTPACK = $6
set N_ARGS          = $#argv

#echo "arg(1) = SOURCE_DIR      = "${SOURCE_DIR}
#echo "arg(2) = INSTALL_DIR     = "${INSTALL_DIR}
#echo "arg(3) = EECFI_DIR       = "${EECFI_DIR}
#echo "arg(4) = EE_XML_DIR      = "${EE_XML_DIR}
#echo "arg(5) = DATAPACK        = "${DATAPACK}
#echo "arg(6) = INSTALLTESTPACK = "${INSTALLTESTPACK}
#echo "nargs  = "${N_ARGS}

##############################################################################
# 1a. check if the nr. of parameters is correct
##############################################################################

if ( "${N_ARGS}" != "6" ) then
  echo "ERROR: nr. of arguments differs from the expected 6 \!\!\!"
  goto usage
endif

echo "argcheck ok"

##############################################################################
# issue a message to acknowledge recognising the "dontuse" switch
##############################################################################
if ( "${EECFI_DIR}" == "dontuse" ) then
  echo "Not using the ee_cfi library for L2Bp building."
endif
if ( "${EE_XML_DIR}" == "dontuse" ) then
  echo "Not using the libxml2 library for L2Bp building."
endif

##############################################################################
# 1b. check if the sources are in the indicated place
#     by looking at some key files/subdirs
##############################################################################

if (!(-e "${SOURCE_DIR}")) then
  echo "ERROR: source dir does not exist or is not accessible...."
  goto usage
endif

set TEST_DIR = MieCoreProcessing
if (!(-e "${SOURCE_DIR}/${TEST_DIR}")) then
  echo "ERROR: the ${TEST_DIR} dir does not exist or is not accessible in"
  echo "the given source dir. Something seems wrong with this installation..."
  goto usage
endif

set TEST_DIR = RayleighBrillouinProcessing
if (!(-e "${SOURCE_DIR}/${TEST_DIR}")) then
  echo "ERROR: the ${TEST_DIR} dir does not exist or is not accessible in"
  echo "the given source dir. Something seems wrong with this installation..."
  goto usage
endif

set TEST_FILE = Set_Makeoptions.sc
if (!(-e "${SOURCE_DIR}/${TEST_FILE}")) then
  echo "ERROR: the ${TEST_FILE} file does not exist or is not accessible in"
  echo "the given SOURCE_DIR. Something seems wrong with this installation..."
  goto usage
endif

echo "sources ok"

##############################################################################
# 1d. check if the ee_cfi_software is present, and has the expected version
##############################################################################

if ( "${EECFI_DIR}" == "dontuse" ) then
  echo "skipping presence check for ee_cfi library files"
else

  if (!(-e "${EECFI_DIR}")) then
    echo "ERROR: EECFI dir does not exist or is not accessible...."
    goto usage
  endif

  set TEST_DIR = include
  if (!(-e "${EECFI_DIR}/${TEST_DIR}")) then
    echo "ERROR: the ${TEST_DIR} dir does not exists or is not accessible in"
    echo "the given EECFI_DIR. The ee_cfi software seems not correctly installed"
    goto usage
  endif

  set TEST_FILE = include/explorer_file_handling.h
  if (!(-e "${EECFI_DIR}/${TEST_FILE}")) then
    echo "ERROR: the file ${TEST_FILE} does"
    echo "not exists or is not accessible in te given EECFI_DIR."
    echo "The ee_cfi software seems not correctly installed"
    goto usage
  endif

  # remark: if the file does not exist, the TEST_FILE variable remains empty
  # (due to the wildcard) so it cannot be used in the echo commands below ...
  set TEST_FILE = `ls ${EECFI_DIR}/lib/*/libexplorer_file_handling.a`
  if (!(-e "${TEST_FILE}")) then
    echo "ERROR: the file lib/*/libexplorer_file_handling.a"
    echo "does not exists or is not accessible in the given EECFI_DIR."
    echo "The ee_cfi software seems not correctly installed"
    goto usage
  endif

  # ok, all seems alright, so make the symbolic link for our own use
  # to the default name (installation dir of ee_cfi_software might have
  # a different name, like ee_cfi_software_4.2)
  # use the -f option to force overwriting any old links that might exist
  ln -fs ${EECFI_DIR} ${SOURCE_DIR}/ee_cfi_software

  echo "ee_cfi ok"

endif

##############################################################################
# 1f. check if the libxml2.a library can be found
##############################################################################

# remark:
# expected below EE_XML_DIR dir are the paths:
# include/libxml2/libxml/
# LINUX/lib/

# on my system this is installed in: ee_cfi_software/aux_tools/libxml/

if ( "${EE_XML_DIR}" == "dontuse" ) then
  echo "skipping presence check for libxml2 library files"
else

  if (!(-e "${EE_XML_DIR}")) then
    echo "ERROR: the file ${EE_XML_DIR} does not exists or is not accessible" 
    goto usage
  endif

  set EE_XML_INC = ${EE_XML_DIR}/include/libxml2/
  if (!(-e "${EE_XML_INC}")) then
    echo "ERROR: the ${EE_XML_INC} dir does not exists or is not accessible" 
    goto usage
  endif

  set TEST_FILE = ${EE_XML_INC}/libxml/globals.h
  if (!(-e "${TEST_FILE}")) then
    echo "ERROR: the file ${TEST_FILE} does not exists or is not accessible" 
    goto usage
  endif

  # init to a nonsense value
  set TEST_FILE = "[undefined]"

  # try the ls command on the first possible location
  ls ${EE_XML_DIR}/*/lib/libxml2.a >& /dev/null
  if ( $status == 0 ) then
    set TEST_FILE = `ls ${EE_XML_DIR}/*/lib/libxml2.a`
  endif

  # try the ls command on the second possible location
  ls ${EE_XML_DIR}/lib/libxml2.a >& /dev/null
  if ( $status == 0 ) then
    set TEST_FILE = `ls ${EE_XML_DIR}/lib/libxml2.a`
  endif

  set EE_XML_LIB = ${TEST_FILE:h}/
  if (!(-e "${EE_XML_LIB}")) then
    echo "ERROR: the ${EE_XML_LIB}/*/lib/ dir does not exists or is not accessible" 
    goto usage
  endif

  echo "libxml2.a ok"

endif

##############################################################################
# 1f. check if the binary datapack can be found
##############################################################################

if (!(-e ${DATAPACK})) then
  echo "ERROR: cannot acces the given binary datapack file ..."
  echo "the file does not exists or is not accessible ..."
  goto usage
endif

# ok, all the datapack is there, so make the symbolic link for our own use
# use the -f option to force overwriting any old links that might exist
set DATAPACK_WO_PATH = ${DATAPACK:t}
ln -fs ${DATAPACK} ${SOURCE_DIR}/${DATAPACK_WO_PATH}

echo "binary datapack ok"

##############################################################################
# 1g. check if the binary datapack can be found
##############################################################################

if (!(-e ${INSTALLTESTPACK})) then
  echo "ERROR: cannot acces the given installtest datapack file ..."
  echo "the file does not exists or is not accessible ..."
  goto usage
endif

# ok, all the installtest datapack is there, so make the symbolic link for our own use
# use the -f option to force overwriting any old links that might exist
set INSTALLTESTPACK_WO_PATH = ${INSTALLTESTPACK:t}
ln -fs ${INSTALLTESTPACK} ${SOURCE_DIR}/${INSTALLTESTPACK_WO_PATH}

echo "installtest datapack ok"

##############################################################################
# 2. system settings
##############################################################################

# remark: I don't think it is wise to include the compiler choice here
# this still will require manual intervention by either
# sourcing any of trhe Scripts/use_* files, 
# or by setting the needed environment switches.

# run a little script to make sure all other needed scripts are executable
chmod a+x ${SOURCE_DIR}/Scripts/Set_Permissions.sc
cd ${SOURCE_DIR}
Scripts/Set_Permissions.sc

# use the ee_cfi software as default when this script is used:
# a later addition may be to use simple_xml in case the ee_cfi_software
# installation seems missing...

if ( "${EECFI_DIR}" == "dontuse" ) then
  echo "using simple_xml for xml handling"
  ./Scripts/use_simple_xml.sc
  ./Scripts/Set_Systemsettings.sc
else
  echo "using ee_cfi library for xml handling"
  ./Scripts/use_ee_cfi_software.sc
  if ( "${EE_XML_DIR}" == "dontuse" ) then
    ./Scripts/Set_Systemsettings.sc ${EECFI_DIR}
  else
    ./Scripts/Set_Systemsettings.sc ${EECFI_DIR} ${EE_XML_INC} ${EE_XML_LIB}
  endif
endif

echo "system settings ok"

##############################################################################
# 3a. install binary datapack
##############################################################################

# install the files from the binary datapack
./Scripts/install_binary_datapack.sc > /dev/null

if ( $status == 0 ) then
  echo "binary datapack installed"
else
  # run again without redirect to /dev/null
  # to allow the user to view the error output of the script
  ./Scripts/install_binary_datapack.sc
  echo "could not install binary datapack"
  echo "aborting build script"
  exit 1
endif

##############################################################################
# 3b. install installtest datapack
##############################################################################

# install the files from the installtest datapack
./Scripts/install_installtest.sc > /dev/null

if ( $status == 0 ) then
  echo "installtest datapack installed"
else
  # run again without redirect to /dev/null
  # to allow the user to view the error output of the script
  ./Scripts/install_installtest.sc
  echo "could not install installtest datapack"
  echo "aborting build script"
  exit 1
endif

##############################################################################
# 4. run the make system
##############################################################################

\rm -f build_L2BP.log

make -f Makefile.aeolus > build_L2BP.log

echo "software compiled"

##############################################################################
# 5. run the test suite
##############################################################################

#echo "DEBUG: NOT running test suite"
#exit

echo "running test suite"
echo ""
echo "==>Note that the testsuite has several tests in it that deliberately trigger"
echo "   an error, after which the executable will return with nonzero status."
echo "   Some fortran compilers print 'STOP 1' in this case."
echo "   Also most make versions will print a line like:"
echo "      'make[2]: [testoutput.TestErrorHandler] Error 1 (ignored)'"
echo "   for these test cases."
echo "   This is normal and expected output for this test script"
echo "   and should occur 8 times when running the testsuite, for the"
echo "   following tests: "
echo "        TestErrorHandler, difftool (twice), L1B_ee2bufr, "
echo "        TestL1B_ee2bufr, L1B_bufr2ee, TestReadL1Bdata, and test201.done"
echo ""

# NOTE also that on my 64 bit AMD laptop, running FedoraCore8,
# I get 6 times the error "od: write error; od: write error: Broken pipe"
# this is caused by the od command called from Tests/compare_result_hexdump
# It seems the file is too large for the allocated BUFR used by this tool
# I have no idea how to fix this. It probably is a bug in the version of od
# distributed by Fedora, of in the default settings of the pipe implementation
# of this kernel. Since the problem occurs only way into the file, and we only
# inspect the first part of the output of the od command, this currently
# has no consequence for the outputs of the test suite, except
# for the printed errors mentioned above. JK. 29-May-2008.
#
# Note, a bugreport for this issue has been filed here:
# https://bugzilla.redhat.com/show_bug.cgi?id=690209
# JK, 23-Mar-2011.

\rm -f build_L2BP.testlog
make -f Makefile.aeolus test > build_L2BP.testlog

set npassed = `cat ${SOURCE_DIR}/Test/testresults.accumulated | grep -i passed | wc -l`
set nfailed = `cat ${SOURCE_DIR}/Test/testresults.accumulated | grep -i failed | wc -l`
set nskipped = `cat ${SOURCE_DIR}/Test/testresults.accumulated | grep -i skipped | wc -l`
set nmissing = `cat ${SOURCE_DIR}/Test/testresults.accumulated | grep -i "MISSING TEST RESULTS" | wc -l`

echo ""
echo "-------------------------------"
echo "software tests run successfully"
echo "nr of passed  tests: "${npassed}
echo "nr of failed  tests: "${nfailed}
if (${nskipped} != "0") then
  echo "nr of skipped tests: "${nskipped}
endif
if (${nmissing} != "0") then
  echo "nr of missing tests: "${nmissing}
endif
echo "-------------------------------"
echo ""
echo "inspect the file: ${SOURCE_DIR}/Test/testresults.accumulated"
echo "for details on which tests passed successfuly, failed, or where skipped"

##############################################################################
# 6. print on "installation succeeded" message
##############################################################################

# remove the signalling file again
\rm Scripts/running_build_script

echo "==============================================="
echo "software has been successfully build and tested"
echo "==============================================="

##############################################################################
# 4. do the install step
##############################################################################

./Scripts/install_L2BP.sc ${INSTALL_DIR}

# end of this script in case everything is ok
exit

##############################################################################
# usage text to be printed in case of problems
##############################################################################
usage:
  echo "usage:"
  echo "build_L2BP.sc [SOURCE_DIR] [INSTALL_DIR] [EECFI_DIR] [EE_XML_DIR] \\"
  echo "              [BINARY DATAPACK] [INSTALLTEST DATAPACK]"
  echo " or "
  echo "build_L2BP.sc [SOURCE_DIR] [INSTALL_DIR] dontuse dontuse \\"
  echo "              [BINARY DATAPACK] [INSTALLTEST DATAPACK]"
  echo ""
  echo " but you called it like this: "
  echo ""
  echo "build_L2BP.sc "${argv}
  echo ""
  echo " *** aborting script ***"

  # remove the signalling file again
  \rm Scripts/running_build_script

  exit 1
