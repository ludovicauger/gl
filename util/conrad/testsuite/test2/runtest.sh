#!/usr/bin/env bash
#set -e
#export BUFR_TABLES="../../../../../bufrtables/" 
# Sorry, I don't know how to refer to these in a good way (MartinG):
exe=../../linuxgfortran.prorad/bin/conrad_mfbufr_readwrite
args=""
lines=2700
inputfile=../data/2009110912_07083.bfr 
outputfile=mfbufr_first.bfr

for f in $exe $inputfile; do
    [ -f $f ] || { echo "File not found: $f. Aborting";exit 1; }
done

for prereq in bufrread.pl;do
    which $prereq >/dev/null || { echo "$prereq not found. Aborting";exit 1; }
done
echo "Running \"$exe  $inputfile $outputfile\"..."
$exe $inputfile $outputfile
echo "Running \"bufrread.pl $inputfile |head -n$lines > ${inputfile%.*}.txt\"..."
bufrread.pl $inputfile |head -n$lines > ${inputfile%.*}.txt
echo "Running \"bufrread.pl $outputfile|head -n$lines > ${outputfile%.*}.txt\"..."
bufrread.pl $outputfile|head -n$lines > ${outputfile%.*}.txt
echo "Suggested comparizon tools:"
for tool in diff xxdiff kompare;do
    echo "    $tool $(pwd)/${inputfile%.*}.txt $(pwd)/${outputfile%.*}.txt"
done
echo "Note that quality flags of pixels with missing value indicator is not transferred during conversion"

