#! /bin/ksh
#(C) Nils Wedi 20/05/2001
# filter out only the relevant subdirectories

set -ex

USAGE1="Usage : filter.ksh -i filterstring"
errflg=0
count=0
while getopts i: option
do
   case $option in
   i)  count=`expr $count \+ 2`;filter=$OPTARG;;
   \?) errflg=1;;
   esac
done

shift $count
INPUT=$*

if [ $errflg -ne 0 ] ; then
  echo $USAGE1 >&2
  exit 1
fi

for name in $filter
do 
  INPUT=`echo $INPUT | grep -v $name || true`
done

echo $INPUT
