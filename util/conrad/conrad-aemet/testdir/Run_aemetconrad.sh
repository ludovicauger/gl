#!/bin/sh

SRCDIR=./
BINDIR=$TEMP/prepradar/unstable/src/conrad-aemet/
RADARDATA=./

export OPERA_BUFR_TABDIR=$TEMP/prepradar/unstable/operabufr/ 
export OPERA_BUFR_DEC_VERBOSE=0

export BUFR_TABLES=$TEMP/prepradar/unstable/bufrtables/

BUFRFILE=$RADARDATA/MAD110426125556.RAWBDE5
echo "Processing $BUFRFILE"

rm -f *bufrfile

ln -s $BUFRFILE aemetbufrfile 

$BINDIR/aemetconrad.x | tee Run_aemetconrad_log

# and noe decode with standard BUFR software for testing

/home/ms/es/mdd/BUFRdec/Bufr -i mfbufrfile > mfbufrfile_log

exit
