#!/usr/bin/env csh

set ATMDBDIR = /nobackup/users/kloedej/versiebeheer/adm/atm_database/
set SCENE    = single_RMA_midlat_winter_and_cirrus

MieCoreScan --do_atm_db_scan `ls $ATMDBDIR/$SCENE/*.asc` \
            ../input_data/rangebin_defs/rangebins_wvm1.txt
# \
#            --NoPoissonNoise

# Possible commandline switches:
#        --do_ground_echo_scan
#        --do_atm_db_scan
#        --AccdPrintSignal
#        --NoPoissonNoise
#        --NoErrorMultiplier


#MieCoreScan --do_atm_db_scan \
#            knmi_file.asc \
#            ../input_data/rangebin_defs/rangebins_wvm_tr_nozwc2.txt

#mv MieCoreAtmDBScanResult.dat MieCoreAtmDBScanResult2.dat
#
#MieCoreScan --do_atm_db_scan \
#            ../input_rpt/knmi_file.asc \
#            ../input_data/rangebin_defs/rangebins_wvm_tr_nozwc2.txt
