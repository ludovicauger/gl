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
#   07-Aug-2015 update expected outputs
#   13-Oct-2015 update expected outputs
#   04-Dec-2015 update expected outputs
#   18-Jan-2016 update expected outputs
#   18-Mar-2016 update expected outputs
#   03-Jun-2016 new format for L2B_AUXPAR and update expected outputs
#   17-Jun-2016 updated to use L1B v6.06 products
#   18-Jul-2016 updated to use latest RBC and CAL files
#               from Alains CAL-30-JUN-2016.tar.gz delivery
#   10-Aug-2016 update to changed RepGen and new AUX_MRC testcases

# it is assumed that this script is called from within the
# L2BP software root, so no cd .. will be done here.

installtestname=L2BP_Release_2_30_installtest_20160810.tar.gz
#old:           L2BP_Release_2_30_installtest_20160718.tar.gz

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
