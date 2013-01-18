#!/bin/sh
# the -v options is very usefull for debugging ...
#!/bin/sh -v

##############################################################################
# Documentation:
#
# Input parameters:
# $1 : file name 
# $2 : Parameter
# $3 : Output file name 
#
##############################################################################

if [ $# -lt 2 ] ;  then
  echo "Usage ./stripparm2.sh <input file name>  <output file name>"
  exit 1
fi

sed -e "s: unit\=\"m\"::g"   ${1} >  tmp
sed -e "s: unit\=\"m\/s\"::g"   tmp > ${2} 
##sed -e "s: ::g" ${3}
