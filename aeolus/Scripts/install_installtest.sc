#!/bin/sh

# written by: J. de Kloe, KNMI
# modifications:
#   31-Oct-2012 initial version (based on install_binary_datapack.sc)
#   15-Jan-2014 updated to L1B v6.02 file format
#   16-Jan-2014 change Software_version to 02.10
#   05-Nov-2014 new datapack that includes baseline change
#   17-Feb-2015 new datapack that includes schemaversion split
#   27-Feb-2015 update datapack to new L1B v6.04
#   09-Mar-2015 update expected outputs
#   09-Jun-2015 some new tests and update expected outputs
#   08-Jul-2015 cleanup the note.txt file

# it is assumed that this script is called from within the
# L2BP software root, so no cd .. will be done here.

installtestname=L2BP_Release_2_20_installtest_20150707.tar.gz
#old:           L2BP_Release_2_20_installtest_20150609.tar.gz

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
