#!/usr/bin/env csh

# Modifications:
# 13-Feb-2006 J. de Kloe  added library_definition switch
# 18-Apr-2006 J. de Kloe  removed ECGATE exception

if (-e xml_module) then
  \rm xml_module
endif
ln -fs simple_xml xml_module

if (-e library_definition) then
  \rm library_definition
endif
ln -fs dummy_lib_def library_definition

cd support
if (-e latlon_handling.F90) then
  \rm latlon_handling.F90
endif
ln -fs latlon_handling_simple.F90 latlon_handling.F90
cd ..
