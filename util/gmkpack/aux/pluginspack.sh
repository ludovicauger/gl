#!/bin/bash
########################################################################
#
#    Script pluginspack
#    --------------
#
#    Purpose : In the framework of a pack : to manage compilation of plugins
#    -------  
#
#    Usage : pluginspack
#    -----
#
#    Environment variables :
#    ---------------------
#
########################################################################

export LC_ALL=C

MyTmp=$GMKWRKDIR/pluginspack
mkdir -p $MyTmp
cd $MyTmp
\rm -f *

# The following variable might be used in the individual drivers and 
# preflight/postflight, therefore they should be exported
GMK_SANDBOX=.sandbox
GMK_PLUGINSDIR=plugins
# Main workdir for plugins :
export GMK_PLUGINS_WORKDIR=$TARGET_PACK/$GMKSRC/$GMKLOCAL/$GMK_SANDBOX
# Maind directory where the date of a file named $GMK_PROJECT_NAME can tell which files should update the workdir
export GMK_PLUGINS_TIMESTAMP_DIR=$GMK_PLUGINS_WORKDIR/.time

echo ------ Start compilation of plugins ---------------------------
echo
for dir in $(\ls $GMK_SUPPORT/$GMK_PLUGINSDIR) ; do
  MYPLUGIN=$GMK_SUPPORT/$GMK_PLUGINSDIR/$dir
  export GMK_PROJECT_NAME=$(echo $(cat $MYPLUGIN/project_name 2>/dev/null))
  if [ -s $MYPLUGIN/driver ] ; then
    echo "$GMK_PROJECT_NAME project ($dir) :"
#   to make sure the driver will be executable :
    \cp $MYPLUGIN/driver driver
    \chmod 755 driver
    ./driver
    \rm driver
  else
    echo "$GMK_PROJECT_NAME project ($dir) : no driver."
  fi
  echo
done
echo ------ End compilation of plugins -----------------------------
echo


echo
# Remove related libraries, libraries "below" and binaries using any of the removed libraries:
# Select related projects:
# In case of a new project, unsafe_projlist should exist to avoid an error message later:
# Add projects "below" :
#
#if [ -f $ICS_ERROR ] ; then
# cat errorlog
#fi

cd $GMKWRKDIR
\rm -rf pluginspack
#if [ -f $ICS_ERROR ] ; then
# echo
# exit 1
#fi
