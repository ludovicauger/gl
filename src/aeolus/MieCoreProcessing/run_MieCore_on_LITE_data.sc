#!/usr/bin/env csh

echo "Usage:"
echo "./run_MieCore_on_LITE_data.sc <scene letter>"

set ATMDBDIR = /nobackup/users/kloedej/versiebeheer_cvs/adm/atm_database/

set LITESCENE = $1

#set LITESCENE = A
#set LITESCENE = B
#set LITESCENE = C
#set LITESCENE = D
#set LITESCENE = E
#set LITESCENE = F
#set LITESCENE = G
#set LITESCENE = H
#set LITESCENE = I
#set LITESCENE = J
#set LITESCENE = K
#set LITESCENE = S
set SCENE    = LiteScene_${LITESCENE}_and_EcmwfColloc_3.6km

echo "using LITE scene: "$LITESCENE
MieCoreScan --do_atm_db_scan `ls $ATMDBDIR/$SCENE/*.asc` \
            ../input_data/rangebin_defs/rangebins_wvm1.txt
#            --NoPoissonNoise

mv MieCoreAtmDBScanResult.dat MieCoreAtmDBScanResult_LITE_${LITESCENE}.dat
