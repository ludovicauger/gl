#!/bin/ksh

#  convert HIRLAM GRIB files to standard GRIB files for MARS

set -ax

# make a temporary directory to collect the MARS source files
BIN=$PWD/../src/

cd $SCRATCH || exit
mkdir hirmar_$$
cd hirmar_$$ ||  exit

YYYY=2007
MM=04
DD=01
HH=00
LLL=024
AF=fc

FILIN=$AF$YYYY$MM${DD}_${HH}+${LLL}

ecp ec:/hirlam/RCRa/${YYYY}/${MM}/${DD}/${HH}/${FILIN}* .



#        explanation of namelist variables.
#        ----------------------------------
#        print=$PRNT,   .t. or .f. for diagnostic printing          
#        mars_database='marsdev',   MARS database
#        mars_database has to be agreed with ECMWF. 'marsdev' is a test database used for development
#        mars_exp='hima',      MARS expects four-character experiment names.
#        mars_class='se',      options: dk/es/fi/ir/is/nl/no/se
#        mars_type ='3v',      3D-Var analysis.  other options are '4v' and 'fc'
#        mars_stream='da',     'daily archive' no other options 
#        ut_dir='$TMPDIR',
#        create_archive_script=.true.,   
#        -----------------------------

cat > namin << @@
&namin 
   mars_database ='marsdev',
   mars_exp      ='hima', 
   mars_class    ='se',
   mars_type     ='fc',
   mars_stream   ='da',
   skip_field(1:8)%lev   = 191,192,193,194,195,196,197,198,
/
@@

$BIN/hirmar.x $( ls ${FILIN}* )

exit


rm -f namin

# execute the archiving script and remove $TMPDIR
chmod 700 ./archiving_script.ksh
./archiving_script.ksh
#rm -f ./archiving_script.ksh 

exit
