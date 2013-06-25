#!/bin/ksh
# A script to create update_hprior sql requests for each member
# 
# usage: create_hprior_sql.ksh -n nmxenkf
#

set -eu
usage="create_hprior_sql.ksh -n nmxenkf"

FLAGS=n:s:

nmxenkf=0
numstr=0
abort=yes
stride=1
while getopts ${FLAGS} i
do
  case $i in
  n)    abort=no; nmxenkf="$OPTARG";;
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
  file=update_hprior_$numstr.sql

  cat > $file <<EOF
//
//-- ODB/SQL file 'update_hprior_$numstr.sql'
//
//   Last updated:  24/02/10
//   By          :  Anne Fouilloux

READONLY;

SET \$tslot = -1;
SET \$kset = 0;

CREATE VIEW update_hprior_$numstr AS
  SELECT
    seqno, entryno, 
    obsvalue,
    an_depar,
    hprior UPDATED,
    FROM   timeslot_index, index, hdr, body, ensemble, enkf[min(\$NMXENKF,$numstr)]
    WHERE  ((\$tslot == -1 AND timeslot@timeslot_index > 0) OR (timeslot@timeslot_index == \$tslot))
    AND  kset = \$kset

;

EOF

done
