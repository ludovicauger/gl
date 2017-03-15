#!/usr/bin/env csh

# a script to choose some installation paths for components
# needed by the L2BP that might differ from installation to installation

# written by:  J. de Kloe, KNMI
# Modifications: 
# J. de Kloe, 27-Jun-2006 added commandline options in case uou want to 
#                         run without user interaction
# D. Tan,     08-Dec-2006 add some commented settings for BUFR compilation
# D. Tan,     13-Dec-2006 Upgrade to Bufr edition 310
# J. de Kloe, 13-Feb-2007 remove a csh incompatibility between linux/unix
# J. de Kloe, 23-Apr-2007 remove interactive part in case simple_xml is 
#                         selected for use.
# J. de Kloe, 22-May-2008 upgrade to BUFR library version 000351
# J. de Kloe, 01-Oct-2008 upgrade to BUFR library version 000360
# J. de Kloe, 31-Jul-2009 added code to allow skipping python scripts
#                         in case python is not installed
# J. de Kloe, 13-Aug-2009 phase out the interactive part of the script
#                         and add call to retrieve_compiler_versions.py
# J. de Kloe, 14-Sep-2009 deleted interactive obsolete code
# J. de Kloe, 14-Sep-2009 removed call to retrieve_compiler_versions.py
#                         because Makeoptions may not yet have been created
#                         when running this script
# J. de Kloe, 29-Jan-2009 added selection of the tar executable to be used
# J. de Kloe, 28-Apr-2011 added check on nr of processor bits (PROC_BITS)
# J. de Kloe, 24-Aug-2011 upgrade to BUFR library version 000387
# J. de Kloe, 08-Sep-2011 small cleanup in libxml settings and 
#                         PROC_NAME handling
# J. de Kloe, 04-May-2012 move 2 use_ scripts to the Scripts dir
# J. de Kloe, 25-Jun-2014 add a RTENV variable to allow defining commands
#                         that modify the shell environment before running a
#                         test executable (as is needed on the CRAY machine
#                         at ECMWF)
# J. de Kloe, 09-Jun-2016 add python handling for Test/Scripts2
# J. de Kloe, 09-Aug-2016 move to new BUFRDC version 000409
#

##############################################################
# set some variables for settings and paths needed during compilation
##############################################################

# The tr command converts to uppercase (translate)
set OSNAME = `uname -s | tr '[a-z]' '[A-Z]' | tr -d " "`
echo "operating system seems to be: $OSNAME"

set HOSTNAME = `hostname | tr '[a-z]' '[A-Z]'`
echo "hostname seems to be: $HOSTNAME"

set UNAME_GET_PROC_OPT = "-p"
if ($OSNAME == "HP-UX") then
    set UNAME_GET_PROC_OPT = "-m"
endif

set PROC_NAME = `uname ${UNAME_GET_PROC_OPT} | tr '[a-z]' '[A-Z]' | tr -d ' '`
    # possible results are:
    # I686 (regular linux workstation)
    # AI64 (for bgaxhpc, 64-bit intel platform)
    # POWERPC (for ecgate, and hpce)
    # SPARC (for sun-bsspapl)
    # IA64 (for bilbo HP-UX at ECMWF)

switch ($PROC_NAME)
case "I386":
case "I486":
case "I586":
case "I686":
  # for 32-bits set this to an empty string
  set PROC_BITS = 
  breaksw
case "IA64":
case "X86_64":
case "POWERPC":
case "SPARC":
  set PROC_BITS = 64
  breaksw
default:
  # unknown processor type, assume its 32-bits compatible
  set PROC_BITS = 
endsw

# directories may be absolute or relative to the ee_cfi_wrapper_module 
# this variable is used by the makefiles during compilation, therefor
# the ../ is necessary
set EE_DIR     = ../ee_cfi_software/

if (-e "${EE_DIR}aux_tools/libxml") then
  # use the custom locations where libxml2 was installed
  set EE_XML_INC = ${EE_DIR}aux_tools/libxml/include/libxml2/
  set EE_XML_LIB = ${EE_DIR}aux_tools/libxml/${OSNAME}${PROC_BITS}/lib/
else
  # use the default locations for a normal linux system
  set EE_XML_INC = /usr/include/libxml2/
  set EE_XML_LIB = /usr/lib${PROC_BITS}/
endif
#NOTE: use as alternative libxml, libxml2, libxml-devel, libxml2-devel

# directories should be relative to the BUFR_file_handling 
set BUFR_VERSION=000409
set BUFR_INSTALL_DIR=../BUFR_install
set BUFR_TABLE_DIR=../BUFR_tables

# optionally define some code that modifies the runtime environment
# of the test executables that we run in our automatic test sequence.
# This string should contain bash compatible shell script code, and will
# be run by the Makefile just before executing an executable.
# NOTE1: the string must be quoted here if it contains multiple words
#        like this: set RTENV = "test jos"
# NOTE2: the string must end with a semicolon. This cannot be added in the
#        Makefiles since it gives errors when RTENV is empty.

# default is empty:
set RTENV =
# for testing:
#set RTENV = "echo 'Hello Jos';"
# needed for CRAY ftn on ECMWF
#set RTENV = "export FILENV=FILETMP;assign -y on g:sf;"

# having this number in a variable is usefull to allow
# printing it to the logfile. This may come in very usefull when
# external users start to send us logfiles with errors/problems ....
set L2BP_VERSION=`grep software_version support/aeolusconstants.F90 | cut -s -d'"' -f2`

# The following settings may need to be activated/modified for
# compiling the ee2bufr convertor
#set ARCH  = linux
#set CNAME = # default for CNAME can be blank
#TODO: scripting to change these settings interactively
#      Should be set in build_L2BP.[*.]sc, then
#      passed as arguments to this script, which
#      should then write them to Systemsettings.

# the version of the tar tool to be used
# We prefer to use the gnu version, which on some platforms is called
# gnutar, on other platforms just tar (but then installed in a non-default
# directory). Luckily on most unix platforms it is just called tar and
# available in a default directory.
set TAR_EXE = tar

##############################################################
# try to find a proper tar version
##############################################################

switch ($OSNAME)
case "AIX":
  switch ($HOSTNAME)
  case "ECGA*":
    set TAR_EXE = gnutar
    breaksw
  case "HPC*":
    # on hpcd/hpce/hpcf gnutar is located in /usr/local/bin
    set TAR_EXE = /usr/local/bin/tar
    breaksw
  endsw
breaksw
case "SUNOS":
  # on te KNMI sun systems use gnutar
  set TAR_EXE = gnutar
  breaksw
case "LINUX":
  # on linux systems just use the default tar
  set TAR_EXE = tar
  breaksw
case "SUPER-UX":
  # on MF NEC-SX
  set TAR_EXE = tar
  breaksw
case "IRIX":
  # on irix use a custom installed tar executable
  set TAR_EXE = ~/bin/gnutar
  breaksw
case "IRIX64":
  set TAR_EXE = ~/bin/gnutar
  breaksw
default:
  # on all others also try to use tar
  set TAR_EXE = tar
  breaksw
endsw

##############################################################
# check to see if a proper python2 version is available
##############################################################

set PYTHON_VERSION = `python -V |& cut -d' ' -f2`
set PYTHON_MAJOR_VERSION = `echo ${PYTHON_VERSION} | cut -d'.' -f1`
if ("${status}" != "0") then
    PYTHON_MAJOR_VERSION = "-1"
endif

#echo "Python version:       "${PYTHON_VERSION}
#echo "Python major version: "${PYTHON_MAJOR_VERSION}

set PYTHON_AVAILABLE = 0
switch (${PYTHON_MAJOR_VERSION})
case [2]:
  #echo "Suitable python version found."
  set PYTHON_AVAILABLE = 1
  breaksw
case [-1]:
  echo "Sorry, python seems not installed, all python scripts"
  echo "in the L2BP test suite will be disabled."
  breaksw
case [01]:
  echo "Sorry, your python version is too old, all python scripts"
  echo "in the L2BP test suite will be disabled."
  breaksw
case [34]:
  echo "Sorry, your python version is too new, the L2BP python"
  echo "scripts are not compatible with this version. All python scripts"
  echo "in the L2BP test suite will be disabled."
  breaksw
default:
  echo "Content of the PYTHON_MAJOR_VERSION not recognised."
  echo "Disabling use of python scripts in the L2BP test suite."
  breaksw
endsw

# moved this call to retrieve_compiler_versions.sc to allow it to
# be run only after Set_Makeoptions.sc is executed
#if ( "${PYTHON_AVAILABLE}" == "1") then
#  # call a little python script to retrieve and store
#  # the f90, c and python compiler versions
#  cd Scripts
#  ./retrieve_compiler_versions.py
#  cd ..
#endif

cd Test/Scripts/
\rm -f Make_Targets_Python

if ( "${PYTHON_AVAILABLE}" == "1") then
  #echo "python is available"
  # this symlink activates testing the python tests in our test suite
  ln -s Make_Targets_Python.available Make_Targets_Python
else
  echo "python is NOT available"
  # this symlink disables testing the python tests in our test suite
  ln -s Make_Targets_Python.dummy Make_Targets_Python
endif
cd ../..

cd Test/Scripts2/
\rm -f Make_Targets_Python

if ( "${PYTHON_AVAILABLE}" == "1") then
  #echo "python is available"
  # this symlink activates testing the python tests in our test suite
  ln -s Make_Targets_Python.available Make_Targets_Python
else
  echo "python is NOT available"
  # this symlink disables testing the python tests in our test suite
  ln -s Make_Targets_Python.dummy Make_Targets_Python
endif
cd ../..

##############################################################
# handle the provided arguments
##############################################################

set N_ARGS      = $#argv
if ( ("${N_ARGS}" != "0") && ("${N_ARGS}" != "1") && ("${N_ARGS}" != "3")) then
  echo "ERROR in usage of Set_Systemsettings script..."
  echo "nr of commandline options should be either 0 or 3, but seems ${N_ARGS}"
  echo "usage:"
  echo "   Set_Systemsettings"
  echo "or:"
  echo "   Set_Systemsettings [EE_DIR]"
  echo "or:"
  echo "   Set_Systemsettings [EE_DIR] [EE_XML_INC] [EE_XML_LIB]"
  exit 1
endif

# non-interactive part
if ("${N_ARGS}" == "1") then
  set EE_DIR     = $1
endif
if ("${N_ARGS}" == "3") then
  set EE_DIR     = $1
  set EE_XML_INC = $2
  set EE_XML_LIB = $3
endif

# if the library_definition exists, which means one of the scripts
# ./Scripts/use_ee_cfi_software.sc or ./Scripts/use_simple_xml.sc
# was already applied, see which one is active
set USE_EE_CFI = 1
if (-e "library_definition") then
  grep explorer_file_handling library_definition >& /dev/null
  if ( $status != 0) then
    # this means the word "explorer_file_handling" was not found in the
    # library_definition file, so we are using simple_xml
    set USE_EE_CFI = 0
  endif
endif

##############################################################
# For the mpi setting is just hardcoded here to use
# the dummy mpi module (aeolus_mpi_dummy.F90) in the DirectbinaryIO 
# directory. This is always used in the standalone build.
#
# If a user wishes to use MPI he should manually edit the
# generated Systemsettings file. Alternatively we could make this
# setting an input option for this Set_Systemsettings script.
#
# Note that on systems with mpi capability, usually a command
# like mpif90 for compilation is available, which can be set
# using the Scripts/use_mpif90 file. When this compilername is used
# no special library needs to be passed to the build stage,
# so there is no need to define a variable to hold this library
# name for mpi at the moment.
#
# Note also that ECMWF uses the F77 interface of MPI, and has constructed
# its own F90 wrapper interface around it. Therefore, to allow use
# of MPI in the ECMWF IFS system, a dedicated aeolus mpi module 
# is available as well. If ECMWF decides to move the to F90 MPI interface
# in the future, this is easily handled by switching to the
# aeolus mpi mpi wrapper.

# MPI setting
set MPI_INTERFACE = dummy
#set MPI_INTERFACE = ecmwf
#set MPI_INTERFACE = mpi

set OBJECTS_DUMMY_MPI = ../DirectBinaryIO/dummympi.o

##############################################################
# then build the Systemsettings file
##############################################################

set file = "Systemsettings"

# remove any old version of this file, to prevent trouble
# for users that have the noclobber setting switched on
\rm -f ${file}

# NOTE: the following variable definitons should not contain
#       spaces around the '=' assignment, because otherwise
#       it is impossible to include them in a .sh script !

echo "#     machine properties:"                >  ${file}
echo "OSNAME=${OSNAME}"                         >> ${file}
echo "PROC_BITS=${PROC_BITS}"                   >> ${file}
echo " "                                        >> ${file}
echo "#Some system path settings:"              >> ${file}
echo "EE_DIR=${EE_DIR}"                         >> ${file}
echo "EE_XML_INC=${EE_XML_INC}"                 >> ${file}
echo "EE_XML_LIB=${EE_XML_LIB}"                 >> ${file}
echo " "                                        >> ${file}
echo "#     BUFR settings:"                     >> ${file}
echo "BUFR_VERSION=${BUFR_VERSION}"             >> ${file}
echo "BUFR_INSTALL_DIR=${BUFR_INSTALL_DIR}"     >> ${file}
echo "BUFR_TABLE_DIR=${BUFR_TABLE_DIR}"         >> ${file}
echo " "                                        >> ${file}
echo "#     MPI settings:"                      >> ${file}
echo "MPI_INTERFACE=${MPI_INTERFACE}"           >> ${file}
echo " "                                        >> ${file}
echo "#     Software Version:"                  >> ${file}
echo "L2BP_VERSION=${L2BP_VERSION}"             >> ${file}
echo " "                                        >> ${file}
echo "#     Python settings:"                   >> ${file}
echo "PYTHON_AVAILABLE=${PYTHON_AVAILABLE}"     >> ${file}
echo " "                                        >> ${file}
echo "#     tar executable to be used:"         >> ${file}
echo "TAR_EXE=${TAR_EXE}"                       >> ${file}
echo " "                                        >> ${file}
echo "#     Runtime env settings:"              >> ${file}
#echo 'RTENV="'${RTENV}'"'                       >> ${file}
echo 'RTENV='${RTENV}                           >> ${file}
echo " "                                        >> ${file}

#echo "using the following System settings:"
#cat ${file}

# just step into one of the subdirectories, since the files in EE_DIR
# to be checked below all start with "../ee_cfi_software"
# It does not matter which one we choose here.
cd main

# some extra sanity checks
if ( "${USE_EE_CFI}" == "1" ) then
if (-e "${EE_DIR}") then
  #echo "command: ls -l ${EE_DIR}"
  #ls -l ${EE_DIR}

  if (-e "${EE_XML_INC}libxml/globals.h") then
    #echo "command: ls -l ${EE_XML_INC}libxml/globals.h"
    #ls -l ${EE_XML_INC}libxml/globals.h
  else
    echo "ERROR: file ${EE_XML_INC}libxml/globals.h"
    echo "seems not present on this system"
    echo "value of the EE_XML_INC variable seems invalid"
    echo "or the libxml include files are not yet installed"
    echo "building of the ee_cfi_wrapper module will fail"
    exit 1
  endif

  if (-e "${EE_XML_LIB}libxml2.a") then
    #echo "command: ls -l ${EE_XML_LIB}libxml2.a"
    #ls -l ${EE_XML_LIB}libxml2.a
  else
    if (-e "${EE_XML_LIB}libxml2.so") then
      #echo "command: ls -l ${EE_XML_LIB}libxml2.so"
      #ls -l ${EE_XML_LIB}libxml2.so
    else
	echo "ERROR: a file named ${EE_XML_LIB}libxml2.a"
	echo "or a file named ${EE_XML_LIB}libxml2.so"
	echo "seems not present on this system"
	echo "value of the EE_XML_LIB variable seems invalid"
	echo "or the libxml2 library is not yet installed"
	echo "building of the ee_cfi_wrapper module will fail"
	exit 1
    endif
  endif
else
  echo "WARNING: directory ${EE_DIR}"
  echo "seems not present on this system"
  echo "value of the EE_DIR variable seems invalid"
  echo "or the ee_cfi_software is not yet installed"
  echo "building of the ee_cfi_wrapper module will fail"
  echo "use the ./Scripts/use_simple_xml script to tell the software"
  echo "that it should build without ee_cfi_software"
endif
endif

