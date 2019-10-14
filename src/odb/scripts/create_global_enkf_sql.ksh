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
for ((numstr=$stride;numstr<$nmxenkf+1;numstr=$numstr+$inc))
do
  inc=$stride
  file=global_enkf_hdr_$numstr.sql

  cat > $file <<EOF
//
//-- ODB/SQL file 'global_enkf_hdr_$numstr.sql'
//
//   Last updated:  
//   By          :  Anne Fouilloux

READONLY;

CREATE VIEW global_enkf_hdr_$numstr AS
  SELECT
    seqno,  //hdr
    body.offset, //hdr
    body.len, //hdr
    lat,  //hdr
    lon,  //hdr
    date,  //hdr
    time,  //hdr
    obstype, //hdr
    codetype, //hdr
    reportype, //hdr
    stalt,  //hdr
    orography, //modsurf
    satellite_identifier, //sat
    sensor,  //hdr
   FROM hdr,sat,modsurf
;


EOF
  file=global_enkf_body_$numstr.sql

  cat > $file <<EOF
//
//-- ODB/SQL file 'global_enkf_$numstr.sql'
//
//   Last updated:  
//   By          :  Anne Fouilloux

READONLY;

CREATE VIEW global_enkf_body_$numstr AS
  SELECT
<<<<<<< HEAD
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
    qc_a,
    qc_l,
    qc_pge  UPDATED,
    datum_anflag   UPDATED,
    datum_status   UPDATED,
    datum_event1   UPDATED,
    obsvalue,
    jacobian_peak,
    jacobian_hpeak,
    hprior@enkf[1:min(\$NMXENKF,$numstr)],
   FROM hdr,body,errstat,modsurf,ensemble, enkf[1:min(\$NMXENKF,$numstr)]
   WHERE datum_status.passive = 0
=======
    varno,    //body
    vertco_reference_1,  //body
    vertco_reference_2,  //body
    fg_depar,  //body
    an_depar  UPDATED,  //body
    biascorr_fg,  //body
    biascorr,  //body
    obs_error,  //errstat
    final_obs_error  UPDATED, //errstat
    qc_a,  //body
    qc_l,  //body
    qc_pge  UPDATED,  //body
    datum_anflag   UPDATED, //body
    datum_status   UPDATED, //body
    datum_event1   UPDATED, //body
    obsvalue, //body
    jacobian_peak,  //body
    jacobian_hpeak, //body
    hprior@enkf[1:min(\$NMXENKF,$numstr)], //enkf
   FROM body,errstat, ensemble,enkf[1:min(\$NMXENKF,$numstr)]
>>>>>>> mf-CY46T1_bf.02
;

EOF

done
