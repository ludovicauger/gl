#!/bin/ksh
# A script to create links for update_hprior sql requests
# 
# usage: create_hprior_links.ksh -n nmxenkf
#

set -eu
usage="create_global_enkf_sql.ksh -n nmxenkf"

FLAGS=n:

nmxenkf=0
numstr=0
abort=yes
while getopts ${FLAGS} i
do
  case $i in
  n)    abort=no; nmxenkf="$OPTARG";;
  *)    abort=yes;break;;
  esac
done

if [[ "$abort" = "yes" ]] ; then
  echo "$usage" >&2
  exit 1
fi

for ((numstr=1;numstr<$nmxenkf+1;numstr++))
do
  file=global_enkf_$numstr.sql

  ln -s ../ddl/$file $file

done
