#!/bin/ksh

set -ex

which partition_dbase

rm -f testpar_*odb

# Split the gpsro sample into 10 partitions
mpiexec -np 1 partition_dbase -i gpsro_sample.odb -o testpar_{poolno}a.odb -f1 odb2 -f2 odb2 -inp 1 -outp 10

# Repeat, but this time running on more PEs
mpiexec -np 8 partition_dbase -i gpsro_sample.odb -o testpar_{poolno}b.odb -f1 odb2 -f2 odb2 -inp 1 -outp 10

# Check that results are identical whether running on 1 processor, or many
for file in $(ls testpar_*a.odb);do
   ls -altr  $file
   ls -altr  ${file%a.odb}b.odb
   diff $file ${file%a.odb}b.odb
done

[[ $? -eq 0 ]] && echo 'Partitioned data files are identical regardless of how many PEs used to run partition_dbase :: PASSED.'
