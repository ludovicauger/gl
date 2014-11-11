#!/usr/bin/env csh

# a script to recompile only the changed routines of the BUFR
# library, without untarring a fresh copy of the package 
# to allow easy recompilation in case I have to insert debug prints
# inside the BUFR library source code itself ....

# make sure we are in the proper dir
cd ../BUFR_install/

set option1 = `cat actual_compile_options.txt| head -1 | tail -1`
set option2 = `cat actual_compile_options.txt| head -2 | tail -1`
set option3 = `cat actual_compile_options.txt| head -3 | tail -1`
set option4 = `cat actual_compile_options.txt| head -4 | tail -1`

echo "option1 = [${option1}]"
echo "option2 = [${option2}]"
echo "option3 = [${option3}]"
echo "option4 = [${option4}]"

set BUFRVERSION = `grep BUFR_VERSION ../Systemsettings | cut -d'=' -f2`
echo "BUFRVERSION = [${BUFRVERSION}]"

cd bufr_${BUFRVERSION}
make ${option1} ${option2} ${option3} ${option4}
cp libbufr.a ..

echo "done"
