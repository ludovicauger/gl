#!/bin/bash
########################################################################
#
#    Script mkdircppack
#    ---------------------
#
#    Purpose : In the framework of a pack : to copy $1 to $2, preserving the
#    -------   directory tree of $1
#              Called by preflightpack/postflightpack
#
#    Usage : mkdircppack  $1 $2
#    -----
#            input : $1 : file to copy with its tree
#                    $2 : target directory
#
########################################################################

if [ -d $1 ] ; then
  if [ ! -d $2/$1 ] ; then
    mkdir -p $2/$1
    echo "dir  : $1"
  fi
else
  DIR=$(dirname $1)
  if [ ! -d $2/$DIR ] ; then
    mkdir -p $2/$DIR
  fi
  \cp $1 $2/$DIR/$(basename $1)
  echo "file : $1"
fi
