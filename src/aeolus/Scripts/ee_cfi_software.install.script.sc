#!/usr/bin/env csh 

# written by:  J. de Kloe
# created:     19-May-2005
# last change: 18-Jul-2011
# purpose: intended to make ee-cfi library installation easier

# define the installation dir
set CFI_INSTALL = ./ee_cfi_software_4.2/
set CURRENT_PWD = $PWD

# define the source for the tar files
set SOURCE_DIR = ../../ee_cfi_install_files/

# the actual ee_cfi software package
#set package1   = EXPLORERCFI_3_2_LINUX.tar
#set package1   = EXPLORERCFI_3_3_LINUX.tar
#set package1   = EXPLORERCFI_3_4_LINUX.tar
#set package1   = EXPLORERCFI_3_5_LINUX.tar
#set package1   = EXPLORERCFI_3_6_LINUX.tar
#set package1   = EXPLORERCFI_3_7_LINUX.tar
#set package1   = EXPLORERCFI_3_7_1_LINUX.tar
#set package1   = EXPLORERCFI_3_7_2_LINUX.tar
#set package1   = EXPLORERCFI_4_0_LINUX.tar
set package1   = EOCFI_4_2_LINUX32.tar

# the xml library
#set package2   = libxml2-257_linuxtar
set package2   = libxml2-2.6.22_LINUX.tar

# the xercesc library
set package3   = xercesc-2.7.0_LINUX.tar

# the example fortran files
#set package4   = fortran_examples.tar

# the example xml schemas
#set package5   = schemas_and_example_files.4.2.tar

# install/unpack the basic ee_cfi software (installation step 1+2)
mkdir -p ${CFI_INSTALL}
cp  ${SOURCE_DIR}${package1}.gz ${CFI_INSTALL}
cd  ${CFI_INSTALL}
chmod u+w ${package1}.gz
gunzip ${package1}.gz
tar xvf ${package1}
\rm -f ${package1}

# create some needed directories (installation step 3)
cd ${CURRENT_PWD}
mkdir -p ${CFI_INSTALL}include
mkdir -p ${CFI_INSTALL}lib
mkdir -p ${CFI_INSTALL}lib/LINUX

# create a number of symbolic links (installation step 4)
cd ${CFI_INSTALL}include

ln -sf ../explorer_file_handling/include/explorer_file_handling.h
ln -sf ../explorer_data_handling/include/explorer_data_handling.h
ln -sf ../explorer_lib/include/explorer_lib.h
ln -sf ../explorer_orbit/include/explorer_orbit.h
ln -sf ../explorer_pointing/include/explorer_pointing.h
ln -sf ../explorer_visibility/include/explorer_visibility.h

# create some more symbolic links (installation step 5)
cd ${CURRENT_PWD}
cd ${CFI_INSTALL}lib/LINUX/

ln -sf ../../explorer_file_handling/lib/LINUX/libexplorer_file_handling.a
ln -sf ../../explorer_data_handling/lib/LINUX/libexplorer_data_handling.a
ln -sf ../../explorer_data_handling/lib/LINUX/xml_validate
ln -sf ../../explorer_lib/lib/LINUX/libexplorer_lib.a 
ln -sf ../../explorer_lib/lib/LINUX/time_conv
ln -sf ../../explorer_orbit/lib/LINUX/libexplorer_orbit.a
ln -sf ../../explorer_orbit/lib/LINUX/gen_dnf
ln -sf ../../explorer_orbit/lib/LINUX/gen_osf_add_drift_cycle
ln -sf ../../explorer_orbit/lib/LINUX/gen_osf_append_orbit_change
ln -sf ../../explorer_orbit/lib/LINUX/gen_osf_change_repeat_cycle
ln -sf ../../explorer_orbit/lib/LINUX/gen_osf_create
ln -sf ../../explorer_orbit/lib/LINUX/gen_pof
ln -sf ../../explorer_orbit/lib/LINUX/gen_rof
ln -sf ../../explorer_orbit/lib/LINUX/orbit_to_time
ln -sf ../../explorer_orbit/lib/LINUX/time_to_orbit
ln -sf ../../explorer_pointing/lib/LINUX/libexplorer_pointing.a 
ln -sf ../../explorer_visibility/lib/LINUX/libexplorer_visibility.a
ln -sf ../../explorer_visibility/lib/LINUX/gen_swath

# install/unpack the xml library (installation step 6)
cd ${CURRENT_PWD}
mkdir -p ${CFI_INSTALL}aux_tools

cp ${SOURCE_DIR}${package2}.gz ${CFI_INSTALL}aux_tools
cd ${CFI_INSTALL}aux_tools/
chmod u+w ${package2}.gz
gunzip ${package2}.gz
tar xvf ${package2}
\rm -f ${package2}

# install/unpack the xercesc library (installation step 7)
cd ${CURRENT_PWD}
cp ${SOURCE_DIR}${package3}.gz ${CFI_INSTALL}aux_tools
cd ${CFI_INSTALL}aux_tools/
chmod u+w ${package3}.gz
gunzip ${package3}.gz
tar xvf ${package3}
\rm -f ${package3}

# install/unpack the fortran examples
#cd ${CURRENT_PWD}
#cp ${SOURCE_DIR}${package4}.gz ${CFI_INSTALL}
#cd ${CFI_INSTALL}
#chmod u+w ${package4}.gz
#gunzip ${package4}.gz
#tar xvf ${package4}
#\rm -f ${package4}

# install/unpack the xml schemas
#cd ${CURRENT_PWD}
#cp ${SOURCE_DIR}${package5}.gz ${CFI_INSTALL}
#cd ${CFI_INSTALL}
#chmod u+w ${package5}.gz
#gunzip ${package5}.gz
#tar xvf ${package5}
#\rm -f ${package5}

#  Note that enabling the XML validation function as explained in the
#  readme file by setting the switch #define validate
#  in the explorer_data_handling example is not needed for linux,
#  only for Mac and windows.
#  (see email Montse pinol 3-jan-2007)

# set some env settings needed for the test run below (installation step 8)
setenv EXPCFI_DEV   ${CURRENT_PWD}/${CFI_INSTALL}
setenv EXPCFI_DIR   ${CURRENT_PWD}/${CFI_INSTALL}
setenv EXPCFI_TOOLS ${CURRENT_PWD}/${CFI_INSTALL}/aux_tools

# if the env setting exists, then append to it, otherwise create it
if ( $?LD_LIBRARY_PATH ) then
  setenv LD_LIBRARY_PATH $EXPCFI_TOOLS/libxml/LINUX/lib:$LD_LIBRARY_PATH
else
  setenv LD_LIBRARY_PATH $EXPCFI_TOOLS/libxml/LINUX/lib
endif

setenv LD_LIBRARY_PATH $EXPCFI_TOOLS/xercesc/lib:$LD_LIBRARY_PATH

# if the env setting exists, then append to it, otherwise create it
if ( $?PATH ) then
  setenv PATH $EXPCFI_TOOLS/xerces-c/bin:$PATH
else
  setenv PATH $EXPCFI_TOOLS/xerces-c/bin
endif

# run the validation programs (installation step 9)
cd ${CURRENT_PWD}/${CFI_INSTALL}/explorer_file_handling/validation
make -f make.LINUX

cd ${CURRENT_PWD}/${CFI_INSTALL}/explorer_data_handling/validation
make -f make.LINUX

cd ${CURRENT_PWD}/${CFI_INSTALL}/explorer_lib/validation
make -f make.LINUX

cd ${CURRENT_PWD}/${CFI_INSTALL}/explorer_orbit/validation
make -f make.LINUX

cd ${CURRENT_PWD}/${CFI_INSTALL}/explorer_pointing/validation
make -f make.LINUX

cd ${CURRENT_PWD}/${CFI_INSTALL}/explorer_visibility/validation
make -f make.LINUX
