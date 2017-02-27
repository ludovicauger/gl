# (C) Copyright 1996-2013 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation nor
# does it submit to any jurisdiction.

# - Try to find IFS
#    Once done this will define
#    + IFS_FOUND - System has IFS
#    + IFS_INCLUDE_DIRS - The IFS include directories
#    + IFS_LIBRARIES - The found IFS libraries
#
# - To help find or set IFS precompiled libraries: following can be set
#    + IFS_CYCLE - /home/rd/rdx/lib/${IFS_CYCLE} and /home/rd/rdx/module/cft/${IFS_CYCLE}
#    or
#    + IFS_INCLUDE_DIR  -  set include directories for IFS
#    + IFS_LIBRARY_DIR  -  search path for IFS libraries
#    or 
#    + ENV{XMOD} and ENV{IFS_CYCLE}  -  search path for IFS include directories
#    + ENV{XLIB}  -  search path for IFS libraries
#
# - To set IFS libraries specific for an experiment:
#    + IFS_EXP_INCLUDE_DIR  -  set extra include directories for experiment
#    + IFS_EXP_LIBRARY_DIR  -  search path for extra libraries for experiment
#    or
#    + ENV{Q2CLIENTROOT}  -  search path for extra dirs for experiments
#    + ENV{LIBS}

# skip if IFS is already found

if( NOT IFS_FOUND )

  set( IFS_SEARCH_LIBRARIES ifs surf trans odbport odb ECMA CCMA satrad ifsaux algor aeolus ifsio fdb emos )
  set( IFS_DUMMMY_LIBRARIES dummy odbdummy )

  set( IFS_EXP_LIBRARY_SEARCH_PATHS  $ENV{LIBS} ${IFS_EXP_LIBRARY_DIR} $ENV{IFS_EXP_LIBRARY_DIR} $ENV{XLIB} )
  set( IFS_PRE_LIBRARY_SEARCH_PATHS  ${IFS_LIBRARY_DIR} $ENV{IFS_EXP_LIBRARY_DIR} /home/rd/rdx/lib/${IFS_CYCLE} /usr/local/lib )

  # Set include directory for IFS compiled units of an experiment
  if( NOT DEFINED IFS_EXP_INCLUDE_DIR )
    if( DEFINED ENV{IFS_EXP_INCLUDE_DIR} )
      set( IFS_EXP_INCLUDE_DIR $ENV{IFS_EXP_INCLUDE_DIR} )
    elseif( DEFINED ENV{EXPVER} )
      if( DEFINED ENV{Q2CLIENTROOT} )
        set( IFS_EXP_INCLUDE_DIR $ENV{Q2CLIENTROOT} )
      else()
        message( WARNING "Could not set experiment IFS include directories:\nIFS_EXP_INCLUDE_DIRS or Q2CLIENTROOT not found in environment variables.\n" )
      endif()
    endif()
  endif()
  if( DEFINED IFS_EXP_INCLUDE_DIR )
    set( IFS_EXP_INCLUDE_DIRS
          ${IFS_EXP_INCLUDE_DIR}/ifs/oops
          ${IFS_EXP_INCLUDE_DIR}/ifs/module
          ${IFS_EXP_INCLUDE_DIR}/ifsaux/module
          ${IFS_EXP_INCLUDE_DIR}/odb/module )
  endif()

  foreach( _ifs_lib ${IFS_SEARCH_LIBRARIES} )
    find_library( IFS_LIBRARY_${_ifs_lib}  NAMES ${_ifs_lib}  PATHS ${IFS_EXP_LIBRARY_SEARCH_PATHS} NO_DEFAULT_PATH )
    if( IFS_LIBRARY_${_ifs_lib} )
      list( APPEND IFS_LIBRARIES ${IFS_LIBRARY_${_ifs_lib}} )
      list( APPEND IFS_EXP_LIBRARIES ${IFS_LIBRARY_${_ifs_lib}} )
    else()
      find_library( IFS_LIBRARY_${_ifs_lib}  NAMES ${_ifs_lib}  PATHS ${IFS_PRE_LIBRARY_SEARCH_PATHS} NO_DEFAULT_PATH )
      if( IFS_LIBRARY_${_ifs_lib} )
        list( APPEND IFS_LIBRARIES ${IFS_LIBRARY_${_ifs_lib}} )
        list( APPEND IFS_PRE_LIBRARIES ${IFS_LIBRARY_${_ifs_lib}} )
      endif()
    endif()
     
    mark_as_advanced( IFS_LIBRARY_${_ifs_lib} )
  endforeach()

# Fix circular dependencies start
  if( IFS_LIBRARY_odb )
    add_library(odb STATIC IMPORTED) 
    set_target_properties( odb PROPERTIES 
        IMPORTED_LOCATION ${IFS_LIBRARY_odb} )
    set( IFS_LIBRARIES "${IFS_LIBRARIES};odb" )
  endif()

  if( IFS_LIBRARY_ifs )
    add_library(ifs STATIC IMPORTED) 
    set_target_properties( ifs PROPERTIES 
        IMPORTED_LOCATION ${IFS_LIBRARY_ifs} )
    set( IFS_LIBRARIES "${IFS_LIBRARIES};ifs" )
  endif()
# Fix circular dependencies end

# Add dummy libraries at the end
  foreach( _dum_lib ${IFS_DUMMMY_LIBRARIES} )
    find_library( IFS_LIBRARY_${_dum_lib}  NAMES ${_dum_lib}  PATHS ${IFS_EXP_LIBRARY_SEARCH_PATHS} NO_DEFAULT_PATH )
    if( IFS_LIBRARY_${_dum_lib} )
      list( APPEND IFS_LIBRARIES ${IFS_LIBRARY_${_dum_lib}} )
      list( APPEND IFS_EXP_LIBRARIES ${IFS_LIBRARY_${_dum_lib}} )
    else()
      find_library( IFS_LIBRARY_${_dum_lib}  NAMES ${_dum_lib}  PATHS ${IFS_PRE_LIBRARY_SEARCH_PATHS} NO_DEFAULT_PATH )
      if( IFS_LIBRARY_${_dum_lib} )
        list( APPEND IFS_LIBRARIES ${IFS_LIBRARY_${_dum_lib}} )
        list( APPEND IFS_PRE_LIBRARIES ${IFS_LIBRARY_${_dum_lib}} )
      endif()
    endif()

    mark_as_advanced( IFS_LIBRARY_${_dum_lib} )
  endforeach()

  if( NOT DEFINED IFS_INCLUDE_DIR )
    if( DEFINED ENV{IFS_INCLUDE_DIR} )
      set( IFS_INCLUDE_DIR $ENV{IFS_INCLUDE_DIR} )
    elseif( DEFINED ENV{XMOD} AND DEFINED ENV{IFS_CYCLE} )
      set( IFS_INCLUDE_DIR "$ENV{XMOD}/$ENV{IFS_CYCLE}" )
    elseif( DEFINED IFS_CYCLE )
      set( IFS_INCLUDE_DIR "/home/rd/rdx/module/cft/${IFS_CYCLE}" )
    endif()  
  endif()
  if( DEFINED IFS_INCLUDE_DIR )
    set( IFS_PRE_INCLUDE_DIRS
            ${IFS_INCLUDE_DIR}/ifs
            ${IFS_INCLUDE_DIR}/ifsaux
            ${IFS_INCLUDE_DIR}/odb )
  endif()

  set( IFS_INCLUDE_DIRS ${IFS_EXP_INCLUDE_DIRS} ${IFS_PRE_INCLUDE_DIRS} )

  # handle the QUIETLY and REQUIRED arguments and set OOPS_FOUND to TRUE
  # if all listed variables are TRUE
  include( FindPackageHandleStandardArgs )
  find_package_handle_standard_args(IFS  DEFAULT_MSG
                                    IFS_LIBRARIES IFS_INCLUDE_DIRS )


  mark_as_advanced( IFS_INCLUDE_DIRS IFS_LIBRARIES )
endif()
