#!/bin/ksh
# A script to create links for a given set of sql requests
# 
# usage: create_links.ksh -f prefix -n nmxenkf
#

set -eu
usage="create_sql.ksh -f prefix -n nmxenkf"

FLAGS=f:n:s:

nmxenkf=0
stride=1
numstr=0
prefix="update_hprior"
abort=yes
while getopts ${FLAGS} i
do
  case $i in
  n)    abort=no; nmxenkf="$OPTARG";;
  f)    abort=no; prefix="$OPTARG";;
  s)    abort=no; stride="$OPTARG";;
  *)    abort=yes;break;;
  esac
done

if [[ "$abort" = "yes" ]] ; then
  echo "$usage" >&2
  exit 1
fi

inc=1
for ((numstr=1;numstr<$nmxenkf+1;numstr=$numstr+$inc))
do
  if [[ $numstr > 4 ]] ;then
    inc=$stride
  fi
  file=$prefix\_$numstr.sql
  if [[ ! -f $prefix\_$numstr.sql ]] ; then
    ln -s ../ddl/$file $file
  fi
done
