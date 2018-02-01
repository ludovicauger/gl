#!/bin/ksh

set -ex

which convert_dbase

rm -f out*odb
rm -f rm?.txt

echo $mpiexec

$mpiexec convert_dbase -i sample.odb -o out.txt -f1 odb2 -f2 ascii

# avoid comparisons of ascii files as free format changes with different compilers

$mpiexec convert_dbase -i out.txt -o out.odb -f1 ascii -f2 odb2

odb sql "select *" -i sample.odb > rm1.txt
odb sql "select *" -i out.odb    > rm2.txt

diff rm1.txt rm2.txt

[[ $? -eq 0 ]] && echo 'Conversion odb2 -> ascii -> odb2. Output file identical to input :: PASSED.'


