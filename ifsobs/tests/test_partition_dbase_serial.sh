#!/bin/ksh

set -ex

which partition_dbase

rm -f testp*odb
echo $mpiexec


# Split the gpsro sample into 10 partitions
$mpiexec partition_dbase -i gpsro_sample.odb -o testp_{poolno}.odb -f1 odb2 -f2 odb2 -inp 1 -outp 10

# Re-partition back from 10 to 1 partition
$mpiexec partition_dbase -i testp_{poolno}.odb -o testp.odb -f1 odb2 -f2 odb2 -inp 10 -outp 1

# Compare the data in the final single partition odb2 with the original input
odb sql "select stdev(obsvalue)" -i gpsro_sample.odb > out1.txt
odb sql "select stdev(obsvalue)" -i testp.odb        > out2.txt
numdiff -r 2e-15 out1.txt out2.txt  # allow negligible floating point differences

odb sql "select sum(time)" -i gpsro_sample.odb > out1.txt
odb sql "select sum(time)" -i testp.odb        > out2.txt
diff out1.txt out2.txt

[[ $? -eq 0 ]] && echo 'After re-partitioning 1 -> 10, 10 -> 1, the data is essentially the same as the original input :: PASSED.'
