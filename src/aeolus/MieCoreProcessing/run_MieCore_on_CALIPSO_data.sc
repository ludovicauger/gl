#!/usr/bin/env csh

echo "Usage:"
echo "./run_MieCore_on_CALIPSO_data.sc <orbit> <segment>"

set ATMDBDIR = /nobackup/users/kloedej/versiebeheer_cvs/adm/atm_database/

set ORBIT   = $1
set SEGMENT = $2

set SCENE = Calipso_Orbit${1}_Segment${2}_and_EcmwfColloc

echo "using CALIPSO scene: "$SCENE
echo "executing command: MieCoreScan --do_atm_db_scan `ls $ATMDBDIR/$SCENE/*.asc` \\"
echo "                               ../input_data/rangebin_defs/rangebins_wvm1.txt"
MieCoreScan --do_atm_db_scan `ls $ATMDBDIR/$SCENE/*.asc` \
            ../input_data/rangebin_defs/rangebins_wvm1.txt

mv MieCoreAtmDBScanResult.dat MieCoreAtmDBScanResult_CALIPSO_orbit_${1}_segment${2}.dat
