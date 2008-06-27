#!/bin/bash
########################################################################
#
#    Script surstuffpack
#    --------------------
#
#    Purpose : In the framework of a pack : to remove what is not used from
#    -------   ec externalised surface
#
#    Usage : surstuffpack $1
#    -----
#               $1 : pack content to update (in/out)
#
#    Environment variables :
#    ---------------------
#
########################################################################
#
packlist=$1
MyTmp=$GMKWRKDIR/surstuffpack
mkdir -p $MyTmp
cd $MyTmp
#
# "Shrink" packlist by removing what is not-used
# ----------------------------------------------
#
echo Check sur content ...
\cp $packlist packlist.bak
for dir in \
  offline \
  ; do
  if [ $(grep ^sur\/${dir}\/ $packlist | wc -l) -ne 0 ] ; then
    echo WARNING : Content of directory sur/$dir is now ignored :
    grep ^sur\/${dir}\/ $packlist
    grep -v ^sur\/${dir}\/ $packlist > mylist
    \mv mylist $packlist
  fi
done
#
cmp -s $packlist packlist.bak
if [ $? -ne 0 ] ; then
  echo
  echo sur final content :
  echo =================
  grep ^sur\/ $packlist
  echo
fi
\rm packlist.bak

cd $GMKWRKDIR
\rm -rf surstuffpack
