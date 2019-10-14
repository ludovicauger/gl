#!/usr/bin/env csh

echo "Usage:"
echo "./run_MieCore_on_7_segments_of_CALIPSO_data.sc <orbit>"

run_MieCore_on_CALIPSO_data.sc ${1} 1
run_MieCore_on_CALIPSO_data.sc ${1} 2
run_MieCore_on_CALIPSO_data.sc ${1} 3
run_MieCore_on_CALIPSO_data.sc ${1} 4
run_MieCore_on_CALIPSO_data.sc ${1} 5
run_MieCore_on_CALIPSO_data.sc ${1} 6
run_MieCore_on_CALIPSO_data.sc ${1} 7

\rm MieCoreAtmDBScanResult_CALIPSO_orbit_${1}_ALL.dat
cat MieCoreAtmDBScanResult_CALIPSO_orbit_${1}_segment*.dat > \
    MieCoreAtmDBScanResult_CALIPSO_orbit_${1}_ALL.dat
