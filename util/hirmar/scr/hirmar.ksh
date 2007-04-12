#!/bin/ksh

#  convert HIRLAM GRIB files to standard GRIB files for MARS

set -ax

export XLFRTEOPTS=namelist=old

# make a temporary directory to collect the MARS source files

mkdir tmp_$$
cd tmp_$$ ||  exit

YYYY=2005
MM=09
DD=01
HH=00
LLL=003
AF=fc

INDIR=/nobackup/smhid4/sm_pkall/hirlam-7.1beta1/DAB/${YYYY}/${MM}/${DD}/${HH}

FILIN=$AF$YYYY$MM${DD}_${HH}+${LLL}

FILES=$( ls $INDIR/${FILIN}* )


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
        mars_database='marsdev',
        mars_exp='hima', 
        mars_class='se',
        mars_type ='fc',
        mars_stream='da',
 &end
@@

../../src/hirmar.x $( ls $INDIR/${FILIN}* )

exit

rm -f namin

# execute the archiving script and remove $TMPDIR
chmod 700 ./archiving_script.ksh
./archiving_script.ksh
#rm -f ./archiving_script.ksh 

exit
