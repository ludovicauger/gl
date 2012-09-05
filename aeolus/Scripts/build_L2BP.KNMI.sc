#!/usr/bin/env csh

# these settings may be changed before starting the L2BP installation

# installation settings
set SOURCE_DIR  = ./
set INSTALL_DIR = ../install

# at KNMI
set EECFI_DIR   = /nobackup/users/kloedej/versiebeheer_cvs_bclap1/adm/L2B_processor/ee_cfi_software_4.2/
#set EE_XML_DIR  = ${EECFI_DIR}aux_tools/libxml
set EE_XML_DIR  = dontuse
set DATAPACK    = ../../`cat ./Scripts/install_binary_datapack.sc | grep "datapackname=" | cut -d'=' -f2`

# at home:
#set EECFI_DIR   = dontuse
#set EE_XML_DIR  = dontuse
#set EECFI_DIR   = /home/jos/werk/ee_cfi_64bit/v4.2/ee_cfi_software_4.2/
#set EE_XML_DIR  =  dontuse
#set DATAPACK    = /home/jos/werk/L2BP_Release2.00_datapack_20110831.tar.gz 

# compiler choice (use the g95 compiler)
source Scripts/use_g95

# make sure the install script is executable
chmod a+x Scripts/build_L2BP.sc

# launch the install script
./Scripts/build_L2BP.sc ${SOURCE_DIR} ${INSTALL_DIR} ${EECFI_DIR} ${EE_XML_DIR} ${DATAPACK}

# second possibility, for use with simple_xml
#./Scripts/build_L2BP.sc ${SOURCE_DIR} ${INSTALL_DIR} dontuse dontuse ${DATAPACK}
