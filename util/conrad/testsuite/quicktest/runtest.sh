#!/usr/bin/env bash
set -e
#export BUFR_TABLES="../../../../../bufrtables/" 
# Sorry, I don't know how to refer to these in a good way (MartinG):
exe=../../linuxgfortran.prorad/bin/conrad_mfbufr_readwrite
inputfile=../data/2009110912_07083.bfr 
for f in $exe $inputfile; do
    [ -f $f ] || { echo "File not found: $f. Aborting";exit 1; }
done
outputfile1=mfbufr_singlewashed.bfr
outputfile2=mfbufr_doublewashed.bfr
echo "Running $exe $inputfile $outputfile1 > out1.log"
$exe $inputfile $outputfile1 > out1.log || { echo "$exe failed, see log."; exit 1; }
cmp $inputfile $outputfile1 || echo "$inputfile $outputfile1 differ (expected)"

echo "Running $exe $outputfile1 $outputfile2 > out2.log"
$exe $outputfile1 $outputfile2 > out2.log|| { echo "$exe failed, see log."; exit 1; }
cmp $outputfile1 $outputfile2 || { echo "$outputfile1 $outputfile2 differ. Test failed. There is probably something wrong in conrad."; exit 1; } && { echo "$outputfile1 $outputfile2 are identical. Test succeeded. Note that this is does not guarantee that the files contain anything useful."; exit 0; }
