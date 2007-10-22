#!/bin/bash
########################################################################
#
#    Script mkdirpack
#    ----------------
#
#    Purpose : In the framework of a pack : to recursively create all
#    -------   mirrors directories from a reference directories tree.
#
#    Usage :  mkdirpack $1
#    -----
#             $1 : absolute pack name
#
#    Environment variables :
#    ---------------------
#          GMKROOT : gmkpack path
#          GMKMAIN : main source directory
#          GMKLOCAL: local source directory
#          GMKSRC  : sources directory
#
########################################################################
#
# Search in main branch, otherwise in all branches :
for vob in $(cat $GMKROOT/conf/projects $GMKROOT/link/*/projlist $HOME/.gmkpack/link/*/projlist 2>/dev/null | sort -u) ; do
  if [ -d $1/$GMKSRC/$GMKMAIN/$vob ] ; then
    echo \"$GMKMAIN\" tree for $vob ...
    cd $1/$GMKSRC/$GMKMAIN
    for dir in $(find $vob -type d -print) ; do
      \mkdir -p $1/$GMKSRC/$GMKLOCAL/$dir
    done
  else
    unset refbranch
    for branch in $(cat $1/.gmkview) ; do
      if [ -d $1/$GMKSRC/$branch/$vob ] ; then
        refbranch=$branch
      fi
    done
    if [ "$refbranch" ] ; then
      echo \"$refbranch\" tree for $vob ...
      cd $1/$GMKSRC/$refbranch
      for dir in $(find $vob -type d -print) ; do
        \mkdir -p $1/$GMKSRC/$GMKLOCAL/$dir
      done
    else
      echo no tree for $vob
    fi
  fi
done
