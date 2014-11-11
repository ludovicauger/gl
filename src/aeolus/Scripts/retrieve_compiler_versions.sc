#!/usr/bin/env csh

##############################################################
# a wrapper script script around retrieve_compiler_versions.py
# to make sure the python code is only executed when a proper
# python installation is available.

# written by:  J. de Kloe, KNMI
# Modifications: 
# J. de Kloe, 14-Sep-2009 initial version
#
##############################################################

# include Systemsettings that have access to the 
# PYTHON_AVAILABLE variable
set PYTHON_AVAILABLE=`cat Systemsettings|grep PYTHON_AVAILABLE|cut -d'=' -f2`
#echo "PYTHON_AVAILABLE=${PYTHON_AVAILABLE}"

if ( "${PYTHON_AVAILABLE}" == "1") then
  # call a little python script to retrieve and store
  # the f90, c and python compiler versions
  cd Scripts
  #echo "python is available"
  ./retrieve_compiler_versions.py
  cd ..
#else
#  echo "python is NOT available"
endif
