#!/usr/bin/env bash
#set -e
#export BUFR_TABLES="../../../../../bufrtables/" 
# Sorry, I don't know how to refer to these in a good way (MartinG):
exe=../../linuxgfortran.prorad/bin/conrad_mfbufr_readwrite
args="-d"
inputfile=../data/2009110912_07083.bfr 
for f in $exe $inputfile; do
    [ -f $f ] || { echo "File not found: $f. Aborting";exit 1; }
done
outputfile1=mfbufr_singlewashed.bfr
outputfile2=mfbufr_doublewashed.bfr

echo "Running $exe $args $inputfile $outputfile1 > out1.log"
$exe $args $inputfile $outputfile1 > out1.log || { echo "$exe failed, see log."; exit 1; }
cmp $inputfile $outputfile1 && { echo "$inputfile $outputfile1 are identical."; }|| { echo "$inputfile $outputfile1 differ (expected)"; } 
# Name of the production of $outputfile1
for f in ??????????_?????_??.*mfbufr_in_dump.*;do mv $f ${outputfile1%.*}_$f;done
for f in ??????????_?????_??.*mfbufr_out_dump.*;do mv $f ${outputfile1%.*}_$f;done

echo "Running $exe $args $outputfile1 $outputfile2 > out2.log"
$exe $args $outputfile1 $outputfile2 > out2.log|| { echo "$exe failed, see log."; exit 1; }
cmp $outputfile1 $outputfile2  && { echo "$outputfile1 $outputfile2 are identical. Test succeeded."; }|| { echo "$outputfile1 $outputfile2 differ. Test failed."; }

# Name of the production of $outputfile2
for f in ??????????_?????_??.*mfbufr_in_dump.*; do mv $f ${outputfile2%.*}_$f;done
for f in ??????????_?????_??.*conrad_dump.*;    do mv $f ${outputfile2%.*}_$f;done
for f in ??????????_?????_??.*mfbufr_out_dump.*;do mv $f ${outputfile2%.*}_$f;done

#echo "Running bufrread.pl on files"
#echo -e '030002\n049227\n049228' > dbz-flag-vr-value.txt
#[ -s 2009110912_07083.txt ] || bufrread.pl --data_only --param dbz-flag-vr-value.txt $inputfile  |head -n1000 > a.txt
#bufrread.pl --data_only --param dbz-flag-vr-value.txt $outputfile1  |head -n1000 > b.txt
#
## Test failed if this point is reached:
#exit 1
