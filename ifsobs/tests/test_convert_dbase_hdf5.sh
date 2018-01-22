#!/bin/ksh

set -ex

which convert_dbase

rm -f out*h5
rm -f rm?.txt

$mpiexec convert_dbase -i sample.odb -o out.h5 -f1 odb2 -f2 hdf

h5diff sample.h5 out.h5
[[ $? -eq 0 ]] && echo 'Output hdf5 file identical to sample :: PASSED.'

$mpiexec convert_dbase -i out.h5 -o out.odb -f1 hdf -f2 odb2

odb sql "select *" -i sample.odb > rm1.txt
odb sql "select *" -i out.odb    > rm2.txt

diff rm1.txt rm2.txt
[[ $? -eq 0 ]] && echo 'hdf5 file converted back to odb2. Output identical to original input odb2 file :: PASSED.'


