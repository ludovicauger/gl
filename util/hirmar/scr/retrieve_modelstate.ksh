#!/bin/ksh

set -vx

#  a script that tries to retrieve a HIRLAM model state file
#  =========================================================

GRBDIR=$SCRATCH
YYYY=2007
MM=04
DD=01
HH=00
LL=024

cat >  marsret <<@@
retrieve,
    database   = marsdev,
    class      = se,
    type       = fc,
    stream     = da,
    expver     = 'hima',
    levtype    = ml,
    level      = all,
    param      = 033.001/034.001/011.001/051.001/071.001/076.001/200.001/058.001,
    date       = $YYYY$MM$DD,
    time       = $HH,
    step       = $LL,
    target     = "$GRBDIR/mars$YYYY$MM${DD}_${HH}+$LL"
retrieve,
    levtype    = sfc,
    level      = 000,
    param      = 001.001/006.001/062.001/063.001/071.001/081.001/083.001/084.001
retrieve,
    level      = 002,
    param      = 011.001/051.001/140.001/141.001
retrieve,
    level      = 010,
    param      = 033.001/034.001
retrieve,
    level      = 702,
    param      = 083.001
retrieve,
    level      = 801,
    param      = 011.001/033.001/034.001/051.001
retrieve,
    level      = 802,
    param      = 011.001/033.001/034.001/051.001
retrieve,
    level      = 803,
    param      = 011.001/033.001/034.001/051.001
retrieve,
    level      = 804,
    param      = 011.001/033.001/034.001/051.001
retrieve,
    level      = 805,
    param      = 011.001/033.001/034.001/051.001
retrieve,
    level      = 901,
    param      = 011.001/051.001/066.001/081.001/086.001/121.001/122.001/
                 128.001/190.001/191.001/192.001/193.001/195.001/199.001
retrieve,
    level      = 902,
    param      = 011.001/051.001/066.001/081.001/086.001/121.001/122.001/
                 128.001/190.001/191.001/192.001/193.001/195.001/199.001
retrieve,
    level      = 903,
    param      = 011.001/051.001/066.001/081.001/086.001/121.001/122.001/
                 128.001/190.001/191.001/192.001/193.001/195.001/199.001
retrieve,
    levtype    = surface,
    level      = 904,
    param      = 011.001/051.001/066.001/081.001/086.001/121.001/122.001/
                 128.001/190.001/191.001/192.001/193.001/195.001/199.001
retrieve,
    level      = 905,
    param      = 011.001/051.001/066.001/081.001/086.001/121.001/122.001/
                 128.001/190.001/191.001/192.001/193.001/195.001/199.001
retrieve,
    level      = 951,
    param      = 011.001/086.001/193.001
retrieve,
    level      = 952,
    param      = 011.001/086.001/193.001
retrieve,
    level      = 953,
    param      = 011.001/086.001/193.001
retrieve,
    level      = 954,
    param      = 011.001/086.001/193.001
retrieve,
    level      = 955,
    param      = 011.001/086.001/193.001
retrieve,
    level      = 998,
    param      = 011.001/086.001
@@

mars < marsret

rm -f  marsret

exit
