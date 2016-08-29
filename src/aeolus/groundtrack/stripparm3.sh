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
  echo "Usage ./stripparm3.sh <input file name> <parm> <output file name>"
  exit 1
fi

sed -e "s:"${2}"::g" ${1} >  tmp
sed -e "s:<::g"   tmp >  tmp1
sed -e "s:>::g"   tmp1 >  tmp2
sed -e "s:=::g"   tmp2 >  tmp3
sed -e "s:count::g"   tmp3 >  tmp4
sed -e "s:\"::g"   tmp4 >  ${3}
##sed -e "s: ::g" ${3}
