#!/bin/bash
########################################################################
#
#    Script depspack
#    ---------------
#
#    Purpose : In the framework of a pack : to build the complete list
#    -------   of depending project sorted in the proper ordering for 
#              compilation
#
#    Usage : depspack $1
#    -----
#              $1 : binary name
#
#    Environment variables :
#    ---------------------
#            GMKROOT : gmkpack root directory
#            ODBETAL : variable set if obs related project are used
#
########################################################################

MyTmp=$GMKWRKDIR/depspack
mkdir -p $GMKWRKDIR/depspack
cd $MyTmp

# main list :
# ---------
if [ -d $GMKROOT/link/$1 ] ; then
  dir=$GMKROOT/link/$1
else
  dir=$HOME/.gmkpack/link/$1
fi
\cp $dir/projlist projlist

# add observations-related projects if missing :
# --------------------------------------------
if [ "$ODBETAL" ] ; then
  for prj in $(cat $GMKROOT/conf/obs_projects 2>/dev/null) ; do
    if [ $(grep -c ^$prj$ projlist) -eq 0 ] ; then
      echo $prj >> projlist
    fi
  done
fi

# Sort projects :
# -------------
\rm -f projlist.ordered
# common ones:
for prj in $(sed '1!G;h;$!d' $GMKROOT/conf/projects) ; do
  if [ $(grep -c ^$prj$ projlist) -ne 0 ] && [ $(grep -c ^$prj$ $GMKROOT/conf/obs_projects) -eq 0 ] ; then
    echo $prj >> projlist.ordered
  fi
done
# forgotten ones:
for prj in $(cat projlist 2>/dev/null) ; do
  if [ $(grep -c ^$prj$ $GMKROOT/conf/projects) -eq 0 ] && [ $(grep -c ^$prj$ $GMKROOT/conf/obs_projects) -eq 0 ] ; then
    echo $prj >> projlist.ordered
  fi
done
# Finally, push the observations-related projects at the end,
# because they should be independent from the forecasting model
# + because of the dummies in odb tarball :-(
for prj in $(cat $GMKROOT/conf/obs_projects 2>/dev/null) ; do
  if [ $(grep -c ^$prj$ projlist) -ne 0 ] ; then
    echo $prj >> projlist.ordered
  fi
done

cat projlist.ordered 2>/dev/null

cd $GMKWRKDIR
\rm -rf depspack
