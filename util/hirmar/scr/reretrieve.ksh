#!/bin/ksh

set -vx

#  a script that tries to archive HIRLAM model levels.
#  ===================================================

GRBDIR=/scratch/ms/se/smk/rere
YYYY=2007
MM=01
DD=01
HH=00
LL=00

cat >  marsarchanml <<@@
retrieve,
    database   = marsdev,
    class      = se,
    type       = 3v,
    stream     = da,
    expver     = 'hima',
    levtype    = modellevels,
    level      = 01/02/03/04/05/06/07/08/09/10/11/12/13/14/15/16/17/18/19/20/
                 21/22/23/24/25/26/27/28/29/30/31/32/33/34/35/36/37/38/39/40,
    param      = 011.001/033.001/034.001/051.001/076.001/200.001,
    date       = $YYYY$MM$DD,
    time       = $HH,
    step       = 00,
    target     = "$GRBDIR/mlev_109_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 000,
    param      = 001.001/006.001/062.001/063.001/071.001/081.001/083.001/084.001,
    target     = "$GRBDIR/surf_000_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 002,
    param      = 011.001/051.001/140.001/141.001,
    target     = "$GRBDIR/surf_002_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 010,
    param      = 033.001/034.001,
    target     = "$GRBDIR/surf_010_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 702,
    param      = 083.001,
    target     = "$GRBDIR/surf_702_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 801,
    param      = 011.001/033.001/034.001/051.001,
    target     = "$GRBDIR/surf_801_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 802,
    param      = 011.001/033.001/034.001/051.001,
    target     = "$GRBDIR/surf_802_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 803,
    param      = 011.001/033.001/034.001/051.001,
    target     = "$GRBDIR/surf_803_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 804,
    param      = 011.001/033.001/034.001/051.001,
    target     = "$GRBDIR/surf_804_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 805,
    param      = 011.001/033.001/034.001/051.001,
    target     = "$GRBDIR/surf_805_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 901,
    param      = 011.001/051.001/066.001/081.001/086.001/121.001/122.001/
                 128.001/190.001/191.001/192.001/193.001/195.001/199.001,
    target     = "$GRBDIR/surf_901_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 902,
    param      = 011.001/051.001/066.001/081.001/086.001/121.001/122.001/
                 128.001/190.001/191.001/192.001/193.001/195.001/199.001,
    target     = "$GRBDIR/surf_902_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 903,
    param      = 011.001/051.001/066.001/081.001/086.001/121.001/122.001/
                 128.001/190.001/191.001/192.001/193.001/195.001/199.001,
    target     = "$GRBDIR/surf_903_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 904,
    param      = 011.001/051.001/066.001/081.001/086.001/121.001/122.001/
                 128.001/190.001/191.001/192.001/193.001/195.001/199.001,
    target     = "$GRBDIR/surf_904_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 905,
    param      = 011.001/051.001/066.001/081.001/086.001/121.001/122.001/
                 128.001/190.001/191.001/192.001/193.001/195.001/199.001,
    target     = "$GRBDIR/surf_905_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 951,
    param      = 011.001/086.001/193.001,
    target     = "$GRBDIR/surf_951_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 952,
    param      = 011.001/086.001/193.001,
    target     = "$GRBDIR/surf_952_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 953,
    param      = 011.001/086.001/193.001,
    target     = "$GRBDIR/surf_953_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 954,
    param      = 011.001/086.001/193.001,
    target     = "$GRBDIR/surf_954_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 955,
    param      = 011.001/086.001/193.001,
    target     = "$GRBDIR/surf_955_an$YYYY$MM${DD}_${HH}+000"
retrieve,
    levtype    = surface,
    level      = 998,
    param      = 011.001/086.001,
    target     = "$GRBDIR/surf_998_an$YYYY$MM${DD}_${HH}+000"
@@

mars < marsarchanml

rm -f  marsarchanml

exit
    class      = se,
    type       = an,
    stream     = da,
