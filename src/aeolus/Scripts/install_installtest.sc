#!/bin/sh

# written by: J. de Kloe, KNMI
# latest change: 01-Sep-2017

# modifications are recorded in the mercurial repository
# that holds the datapack files

# it is assumed that this script is called from within the
# L2BP software root, so no cd .. will be done here.

installtestname=L2BP_Release_3_00_installtest_20170901.tar.gz

# include Systemsettings that have access to the PYTHON_AVAILABLE variable
. ./Systemsettings

# for testing only
# export PYTHON_AVAILABLE=0

if [ "${PYTHON_AVAILABLE}" = "1" ] ; then
  # in this case python will call tar and install the datapack for us
  ./Scripts/DatapackHandler.py $installtestname
else
  echo "python is NOT available;"
  echo "could not check and correct long filenames from datapack ..."

  # run the shell script to unpack the datapack
  ./Scripts/unpack_tarball $installtestname
fi

# remove a text file that may be confusing to the user
\rm note.txt

# NOTE: #? returns the exit status of the previous command
if [ "$?" = "0" ] ; then
  echo "done installing installtest"
  exit 0
else
  echo "installtest installation failed"
  exit 1
fi
