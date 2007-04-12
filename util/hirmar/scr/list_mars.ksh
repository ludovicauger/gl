#!/bin/ksh

set -vx

#  a script that tries to list the content for EXPVER = hima
#  ===================================================

GRBDIR=$SCRATCH
YYYY=2007
MM=04
DD=01
HH=00

cat >  marslist <<@@
list,
    database   = marsdev,
    class      = se,
    type       = fc,
    stream     = da,
    expver     = 'hima',
    date       = $YYYY$MM$DD,
    time       = $HH
@@

mars < marslist

exit
