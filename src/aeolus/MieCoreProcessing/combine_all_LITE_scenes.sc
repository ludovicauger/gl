#!/usr/bin/env csh

set COMBINEDFILE = MieCoreAtmDBScanResult_ALL_LITE_SCENES.dat
set FILELIST = `ls MieCoreAtmDBScanResult_LITE_*.dat`

\rm $COMBINEDFILE
touch $COMBINEDFILE

foreach FILE ($FILELIST)
  echo "Adding file: "$FILE
  echo "#file: "$FILE >> $COMBINEDFILE
  cat $FILE >> $COMBINEDFILE
end

set NUMLINES = `wc -l MieCoreAtmDBScanResult_ALL_LITE_SCENES.dat | cut -d ' ' -f1`
set NUMCOMMENTLINES = `cat MieCoreAtmDBScanResult_ALL_LITE_SCENES.dat | grep '#' | wc -l`
echo "Combined file contains $NUMLINES lines, $NUMCOMMENTLINES are comment lines"

cat MieCoreAtmDBScanResult_ALL_LITE_SCENES.dat | grep '#' | wc -l
