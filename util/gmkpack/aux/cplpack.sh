#!/bin/bash
########################################################################
#
#    Script cplpack
#    --------------
#
#    Purpose : In the framework of a pack : to compile in a local
#    -------   (ie distributed) framework
#
#              Treatment per kinds of files
#
#    Usage : cplpack $1 $2
#    -----
#              $1 : file list of element to compile
#              $2 : directory for compilation
#
#    Environment variables :
#    ---------------------
#
########################################################################
#
export LC_ALL=C
if [ ! -s $1 ] ; then
  exit 0
fi

# Shorten names of include directories:
if [ -s $INCDIR_LIST ] ; then
# cat $INCDIR_LIST
  i=0
  for absdir in $(cat $INCDIR_LIST) ; do
    i=$(($i+1))
    \ln -s $absdir $2/.D[$i]
#   ls -l $2/.D[$i]
  done
fi

# Safe initialization of timing report variables :
if [ ! "$ICS_TIMING_REPORT" ] ; then
  export ICS_TIMING_REPORT=0
else
  if [ ! "$GMK_TIMEFILE_EXTENSION" ] ; then
    export GMK_TIMEFILE_EXTENSION="time"
  fi
fi

# Use hidden files so that they wont be lost from one list to another:
for branch in $(cut -d "@" -f1 $1 | sort -u) ; do
  grep "^${branch}@" $1 | cut -d "@" -f2 > $2/.sublist

  grep "\.y$" $2/.sublist > $2/.subsublist
  if [ -s $2/.subsublist ] ; then
    $GMKROOT/aux/YACC_cplpack.sh $2/.subsublist $2 $branch
  fi

  grep "\.l$" $2/.sublist > $2/.subsublist
  if [ -s $2/.subsublist ] ; then
    $GMKROOT/aux/LEX_cplpack.sh $2/.subsublist $2 $branch
  fi

  grep "\.c$" $2/.sublist > $2/.subsublist
  if [ -s $2/.subsublist ] ; then
    $GMKROOT/aux/C_cplpack.sh $2/.subsublist $2 $branch
  fi

  egrep "(\.cpp$|\.cc$)" $2/.sublist > $2/.subsublist
  if [ -s $2/.subsublist ] ; then
    $GMKROOT/aux/Cpp_cplpack.sh $2/.subsublist $2 $branch
  fi

  grep "\.sql$" $2/.sublist > $2/.subsublist
  if [ -s $2/.subsublist ] ; then
    $GMKROOT/aux/SQL_cplpack.sh $2/.subsublist $2 $branch
  fi

  egrep -v "(\.c$|\.cpp$|\.sql$|\.cc$|\.y$|\.l$)" $2/.sublist > $2/.subsublist
  if [ -s $2/.subsublist ] ; then
    $GMKROOT/aux/FORTRAN_cplpack.sh $2/.subsublist $2 $branch
  fi

done
