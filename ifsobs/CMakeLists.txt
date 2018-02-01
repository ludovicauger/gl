############################################################################################
# cmake options:
#
#       -DCMAKE_BUILD_TYPE=Debug|RelWithDebInfo|Release|Production
#       -DCMAKE_INSTALL_PREFIX=/path/to/install
#
#       -DCMAKE_MODULE_PATH=/path/to/ecbuild/cmake
#
#       -DCMAKE_C_COMPILER=gcc
#       -DCMAKE_C_COMPILER=g++
#
#       -DCMAKE_PREFIX_PATH=/path/to/any/package/out/of/place
#       -DBUILD_SHARED_LIBS=ON

cmake_minimum_required( VERSION 2.8.4 FATAL_ERROR )

project( ifsobs Fortran )

# Add path for custom modules
set( CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake" ${CMAKE_MODULE_PATH} "${CMAKE_CURRENT_SOURCE_DIR}/../ecbuild/cmake")

include( ecbuild_system NO_POLICY_SCOPE )

ecbuild_requires_macro_version( 1.9 )

###############################################################################
# local project

ecbuild_use_package( PROJECT odb VERSION 1.0 REQUIRED )  # ifsaux required for drhook and mpl / odb1 optional
ecbuild_use_package( PROJECT odb_api )
ecbuild_use_package( PROJECT eccodes VERSION 2.0.0 )

ecbuild_add_option( FEATURE ODB_API
                    DESCRIPTION "Build odb2_dbase_mod"
                    DEFAULT ON
                    REQUIRED_PACKAGES "odb_api" )

ecbuild_add_option( FEATURE HDF5
                    DESCRIPTION "Build hdf_dbase_mod"
                    DEFAULT ON
                    REQUIRED_PACKAGES "HDF5 COMPONENTS Fortran Fortran_HL" )

ecbuild_add_option( FEATURE NETCDF
                    DESCRIPTION "Build netcdf_dbase_mod"
                    DEFAULT ON
                    REQUIRED_PACKAGES "NetCDF COMPONENTS F90" )

ecbuild_add_option( FEATURE ECCODES
                    DESCRIPTION "Support bufr files"
                    DEFAULT ON
                    REQUIRED_PACKAGES "eccodes" )

ecbuild_add_option( FEATURE FORTRAN
                    DESCRIPTION "-"
                    DEFAULT ON )

ecbuild_add_option( FEATURE PERFORMANCE_TESTS
                    DESCRIPTION "Run performance tests"
                    DEFAULT ON )

ecbuild_add_option( FEATURE PARALLEL_TESTS
                    DESCRIPTION "Run MPI parallel tests"
                    DEFAULT OFF )


ecbuild_declare_project()

###############################################################################
# some variables/options of this project

ecbuild_enable_fortran( REQUIRED MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/module )

ecbuild_find_fortranlibs( REQUIRED )

# Inherit compile flags from IFS project (FIXME: needs a better solution)
if(CMAKE_PROJECT_NAME MATCHES "ifs")
  set(CMAKE_Fortran_FLAGS_${CMAKE_BUILD_TYPE_CAPS} "${IFS_Fortran_FLAGS} ${IFS_Fortran_FLAGS_${CMAKE_BUILD_TYPE_CAPS}}")
endif()

if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  ecbuild_add_fortran_flags("-fPIC -ffree-line-length-none -fopenmp")
  if(CMAKE_BUILD_TYPE STREQUAL "Debug")
     ecbuild_add_fortran_flags("-Wunused -Wsurprising -pedantic -fbounds-check -ffpe-trap=invalid,zero,overflow -finit-real=snan") # -Warray-temporaries") 
  endif()
endif()

if(CMAKE_Fortran_COMPILER_ID STREQUAL "Intel")
  ecbuild_add_fortran_flags("-assume realloc-lhs")  # enable automatic allocation upon copy

  # Fix CMake default dynamic link flags for ifort
  LIST(REMOVE_ITEM CMAKE_SHARED_LIBRARY_LINK_Fortran_FLAGS -i_dynamic)  # remove deprecated link flag
  LIST(APPEND CMAKE_SHARED_LIBRARY_LINK_Fortran_FLAGS "-shared-intel")  # replace with more recent link flag
endif()

if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  cmake_add_cxx_flags("-fPIC -Wl,--as-needed")
endif()

###############################################################################
# find extra packages

###############################################################################
# Setup required libraries and paths

set( IFSOBS_INCLUDE_DIRS   ${CMAKE_CURRENT_SOURCE_DIR}/src ${CMAKE_CURRENT_SOURCE_DIR}/src )
set( IFSOBS_LIBRARIES      ifsobs )

set(ODB_INCLUDE_DIRS ${ODB_INCLUDE_DIRS} ${ODB_INCLUDE_DIRS}/../module)
# TODO: sort out references to "odb/module" either by inserting in $ODB_INCLUDE_DIRS, or using another variable

set(REQD_LIBS ${ODB_LIBRARIES})

if(HAVE_ODB_API)
   set(REQD_LIBS ${REQD_LIBS} ${ODB_API_LIBRARIES} ${ECKIT_LIBRARIES} Odb_fortran)  # Odb_fortran hard-wired as some odb_api installations don't have this set in $ODB_API_LIBRARIES
endif()

if(HAVE_NETCDF)
   set(REQD_LIBS ${REQD_LIBS} ${NETCDF_LIBRARIES})
endif()

if(HAVE_HDF5)
   set(REQD_LIBS ${REQD_LIBS} ${HDF5_LIBRARIES} ${HDF5_Fortran_HL_LIBRARIES})
endif()

if(HAVE_ECCODES)
   set(REQD_LIBS ${REQD_LIBS} ${ECCODES_LIBRARIES})
endif()

set(REQD_LIBS_NO_IFSOBS ${REQD_LIBS})
set(REQD_LIBS ${REQD_LIBS} ${IFSOBS_LIBRARIES})

###############################################################################
# contents

set_directory_properties( PROPERTIES COMPILE_DEFINITIONS "${ECKIT_DEFINITIONS}" )

get_directory_property( DBASE_DEFINITIONS COMPILE_DEFINITIONS )

add_subdirectory( src )
add_subdirectory( tests )
add_subdirectory( examples )

############################################################################################
# finalize

ecbuild_pkgconfig( NAME ${PROJECT_NAME}
                   DESCRIPTION "iobs - an abstraction layer for observations in IFS"
                   URL "https://software.ecmwf.int/wiki/display/iobs"
                   LIBRARIES ifsobs ) 

ecbuild_install_project( NAME ifsobs )
ecbuild_print_summary()
