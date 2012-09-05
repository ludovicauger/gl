#!/bin/sh

# it is assumed that this script is called from within the
# L2BP software root, so no cd .. will be done here.

datapackname=L2BP_Release2_00_datapack_20111009.tar.gz
# old        L2BP_Release2.00_datapack_20111009.tar.gz
# old        L2BP_Release2_00_datapack_20111009.tar.gz

# include Systemsettings that have access to the PYTHON_AVAILABLE variable
. ./Systemsettings

# for testing only
# export PYTHON_AVAILABLE=0

if [ "${PYTHON_AVAILABLE}" = "1" ] ; then
  # in this case python will call tar and install the datapack for us
  ./Scripts/DatapackHandler.py $datapackname
else
  echo "python is NOT available;"
  echo "could not check and correct long filenames from datapack ..."

  # run the shell script to unpack the datapack
  ./Scripts/unpack_tarball $datapackname
fi

# NOTE: #? returns the exit status of the previous command
if [ "$?" = "0" ] ; then
  echo "done installing binary datapack"
  exit 0
else
  echo "datapack installation failed"
  exit 1
fi
