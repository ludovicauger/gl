#!/bin/ksh
# A script to create global_enkf_.. sql requests for different number of members
# 
# usage: "create_global_enkf_sql.ksh -n nmxenkf -s stride
#

set -eu
usage="create_global_enkf_sql.ksh -n nmxenkf -s stride"

FLAGS=n:s:

nmxenkf=0
numstr=0
abort=yes
stride=5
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
  file=global_enkf_$numstr.sql

  cat > $file <<EOF
//
//-- ODB/SQL file 'global_enkf_$numstr.sql'
//
//   Last updated:  
//   By          :  Anne Fouilloux

READONLY;

CREATE VIEW global_enkf_$numstr AS
  SELECT
    lat,
    lon,
    date,
    time,
    obstype,
    codetype,
    reportype,
    varno,
    seqno,
    vertco_reference_1,
    vertco_reference_2,
    stalt,
    orography,
    fg_depar,
    an_depar  UPDATED,
    biascorr_fg,
    biascorr,
    obs_error,
    final_obs_error,
    qc_a,
    qc_l,
    qc_pge  UPDATED,
    datum_anflag   UPDATED,
    datum_status   UPDATED,
    datum_event1   UPDATED,
    obsvalue,
    jacobian_peak,
    jacobian_hpeak,
    satellite_identifier,
    sensor,
    hprior@enkf[1:min(\$NMXENKF,$numstr)],
   FROM hdr,body,sat,errstat,modsurf,ensemble, enkf[1:min(\$NMXENKF,$numstr)]
   WHERE datum_status = 1
;

EOF

done
