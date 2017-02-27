################################################################################
# cmake options:
#
#       -DCMAKE_BUILD_TYPE=Debug|RelWithDebInfo|Release|Production
#       -DCMAKE_INSTALL_PREFIX=/path/to/install
#
#       -DCMAKE_MODULE_PATH=/path/to/ecbuild/cmake
#
#       -DCMAKE_C_COMPILER=gcc
#       -DCMAKE_CXX_COMPILER=mpCC
#       -DIFS_CYCLE=39r1

cmake_minimum_required( VERSION 2.8.4 FATAL_ERROR )

project( oops_ifs C CXX Fortran)

set( CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/../ecbuild/cmake" ${CMAKE_MODULE_PATH} )
set( CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake" ${CMAKE_MODULE_PATH} )
set( CMAKE_MODULE_PATH "${OOPS_SRC}/cmake" ${CMAKE_MODULE_PATH} )

include( ecbuild_system )

ecbuild_declare_project()

ecbuild_enable_fortran( REQUIRED )

set( BUILD_SHARED_LIBS OFF )

###############################################################################
# dependencies

# Boost
ecbuild_add_extra_search_paths( boost )
set( Boost_MINIMUM_VERSION "1.47" )
find_package( Boost ${Boost_MINIMUM_VERSION} REQUIRED
              COMPONENTS unit_test_framework )
include_directories( ${Boost_INCLUDE_DIR} )

# oops
ecbuild_use_package( PROJECT oops REQUIRED )

# ifs
find_package( IFS REQUIRED )

message( STATUS "[ifs]" )
message( STATUS "  IFS_INCLUDE_DIRS : [${IFS_INCLUDE_DIRS}]")
message( STATUS "  IFS_LIBRARIES    : [${IFS_LIBRARIES}]")

message( STATUS "  GRIB_API_LIB     : [$ENV{GRIB_API_LIB}]" )
message( STATUS "  ECLIB            : [$ENV{ECLIB}]" )
message( STATUS "  EMOSLIB          : [$ENV{EMOSLIB}]" )

link_libraries( $ENV{GRIB_API_LIB} $ENV{ECLIB} $ENV{EMOSLIB} )

###############################################################################
# build OOPS IFS plugin

include_directories( ${CMAKE_CURRENT_SOURCE_DIR} )

include( oops_compiler_flags )

add_subdirectory( model )

add_subdirectory( mains )

###############################################################################
# final

# prepares a tar.gz of your sources and/or binaries
ecbuild_install_project( NAME oops_ifs )

# print the summary of the configuration
ecbuild_print_summary()
