#!/bin/ksh
# A script to create matchup_enkf_.. sql requests for different number of members
# 
# usage: "create_matchup_enkf_sql.ksh -n nmxenkf -s stride
#

set -eu
usage="create_matchup_enkf_sql.ksh -n nmxenkf -s stride"

FLAGS=n:s:

nmxenkf=0
numstr=0
abort=yes
stride=10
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


for ((numstr=$stride;numstr<$nmxenkf+1;numstr=$numstr+$stride))
do
  inc=$stride
  file=matchup_hprior_$numstr.sql

  cat > $file <<EOF
//
//-- ODB/SQL file 'matchup_hprior_$numstr.sql'
//
//
//

SET \$tslot = -1;
SET \$pe = 0;
SET \$hdr_min = 1; // Here: the smallest procid (=global poolno) of the obs.grp. (ECMA)
SET \$hdr_max = 0; // Here: the number of pools in (output) ECMA-database

CREATE VIEW matchup_hprior_$numstr AS
  SELECT seqno  READONLY,            // r/o
         entryno  READONLY,          // r/o
         hprior@enkf[1:min(\$NMXENKF,$numstr)],
    FROM timeslot_index, index, hdr, body, enkf[1:min(\$NMXENKF,$numstr)]
   WHERE target > 0
     AND 1 <= procid - \$hdr_min + 1 <= \$hdr_max
     AND ((\$tslot == -1 AND timeslot@timeslot_index > 0) OR (timeslot@timeslot_index == \$tslot))
     AND report_status.active@hdr
     AND datum_status.active@body
     AND paral(\$pe, procid - \$hdr_min + 1)
;

EOF

done
