#!/bin/ksh
#
# Creates/updates feedback timeseries database (FBTS) of radiosondes
#
# Usage : Fbdecode.ksh AF__xxxxx ... AF__xxxxx
#
# Please note that you may have to re-export FBTS_ROOT
# (i.e. one level above FBTS-dir)
#

set -eu

if [[ $# -lt 1 ]] ; then
  echo "Usage: $0 AF__xxxxx ... AF__xxxxx"
  exit 1
fi

thisdir=$(pwd)

export FBTS_ROOT=${FBTS_ROOT:=/hugetmp/mps/leo}

if [[ ! -d $FBTS_ROOT ]] ; then
  mkdir -p $FBTS_ROOT || {
    echo "***Error: Unable to create dir FBTS_ROOT ($FBTS_ROOT)" >&2
    exit 1
  }
fi

dbname=FBTS

compile=0

if [[ ! -d ${dbname} ]] ; then
  mkdir ${dbname}
  compile=1
fi

if [[ ! -f ${dbname}/lib${dbname}.a ]] ; then
  compile=1
fi

if [[ $compile -eq 1 ]] ; then
  cd ${dbname}

  cat > ${dbname}.ddl <<'EOF'

SET $z = 1;             // GEOPOTENTIAL            
SET $t = 2;             // UPPER AIR TEMPERATURE   
SET $u = 3;             // UPPER AIR U COMPONENT   
SET $v = 4;             // UPPER AIR V COMPONENT   
SET $q = 7;             // SPECIFIC HUMIDITY (Q)   
SET $rh = 29;           // UPPER AIR REL. HUMIDITY 

SET $latlon_rad = 0;    // = 1 if (lat,lon) in radians, otherwise = 0

SET $g = 9.8067; // g-acceleration 

SET $TEMP  = 5;
SET $PILOT = 6;

RESET ALIGN;
RESET ONELOOPER;

CREATE TABLE desc AS (
  poolno pk9int,   // pool number
  statid string,   // station id as character string
  ident pk9int,    // station id as integer
  cksum pk9real,   // input file checksum (unix cksum) to detect duplicate loads
  fsize pk9int,    // input file size
  hdr @LINK,
);

CREATE TABLE hdr AS (
  seqno pk1int,    // observation sequence number (within a pool)
  subtype pk9int,  // ksec1(7) i.e. BUFR subtype
  bufrtype pk9int, // Always == 2 for temps/pilots
  obstype pk9int,  // CMA obstype (5 for temps, 6 for pilots)
  codetype pk9int, // CMA codetype
  lat pk9real,     // latitude in degrees
  lon pk9real,     // longitude in degrees
  stalt pk9real,   // station altitude in meters
  date YYYYMMDD,   // observation date in format YYYYMMDD
  time HHMMSS,     // observation time in format HHMMSS
  numlev pk1int,   // Number of distinct pressure levels
  body @LINK,
);

CREATE TYPE flags_t AS (
 final bit2, // BUFR code table 33209
 fg_qc bit2, // BUFR code table 33208
 depar bit2, // BUFR code table 33207
 an    bit2, // BUFR code table 33206
 blacklist bit2, // BUFR code table 33205
 datum_event bit2, // BUFR code table 33243
);

CREATE TABLE body AS (
  entryno pk1int,           // body entry number for this (lat,lon)
  press pk9real,            // pressure level in Pascals
  varno pk1int,             // variable number; one of ($z, $t, $u, $v, $q, $rh)
  varname string,           // Variable name (for convenience)
  obsvalue pk9real,         // observed value
  units string,             // units of obsvalue (for convenience)
  aux pk9real,              // biascorrected observed value for $t
                            // wind-speed for $u, wind-dir for $v
                            // geopotential height in meters for $z
  fg_depar pk9real,         // first guess departure
  an_depar pk9real,         // analysis departure
  flags flags_t,            // flags
);
EOF

  #-- The purpose of the  following query is to make sure 
  #   the same input file is not loaded twice and
  #   in case of more station data for the same ident, find the 
  #   corresponding pool it belongs to

  cat > check_ident.sql <<'EOF'
SET $ident = -1;
CREATE VIEW check_ident AS
  SELECT poolno, ident, statid, cksum, fsize
  FROM desc
  WHERE ident = $ident
;
EOF

  odbcomp ${dbname}.ddl
  odbcomp -l${dbname} check_ident.sql

fi

cd $thisdir

if [[ -f Fbdecode.F90 ]] ; then
  odbf90 -c -O2 Fbdecode.F90
else
  ar xv $ODB_LIBPATH/libodbmain.a Fbdecode.o
fi
rm -f _odb_glue.*
odbf90 Fbdecode.o -L${dbname} -l${dbname} -lodbport -lifs -lodbport -lodbemos -o Fbdecode.x

export ODB_IO_METHOD=1
export ODB_SRCPATH_$dbname=$dir/${dbname}
export ODB_DATAPATH_$dbname=$dir/${dbname}
export IOASSIGN=$dir/${dbname}/${dbname}.IOASSIGN
export PBIO_BUFSIZE=4000000

set -xv

for f in $*
do
  cd $thisdir
  fdir=$(dirname $f)
  ff=$(basename $f)
  cd $fdir
  $thisdir/Fbdecode.x $(odbcksum $ff) -odb
done

cd $thisdir
cd $dbname
dcagen -F -n -z -q
