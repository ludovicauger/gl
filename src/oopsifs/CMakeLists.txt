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

set( CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake" ${CMAKE_MODULE_PATH} )
set( CMAKE_MODULE_PATH "${OOPS_SRC}/cmake" ${CMAKE_MODULE_PATH} )

include( ecbuild_system )

ecbuild_declare_project()

ecbuild_enable_fortran( REQUIRED )

set( BUILD_SHARED_LIBS OFF )
set( HAVE_OMP ON )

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
include_directories( ${OOPS_INCLUDE_DIRS} )

# ifs
find_package( IFS REQUIRED )

message( STATUS "[ifs]" )
message( STATUS "  IFS_INCLUDE_DIRS : [${IFS_INCLUDE_DIRS}]")
message( STATUS "  IFS_LIBRARIES    : [${IFS_LIBRARIES}]")

message( STATUS "  ATLAS_FORTRAN_LIB: [$ENV{ATLAS_FORTRAN_LIB}]" )
message( STATUS "  ECCODES_LIB      : [$ENV{ECCODES_LIB}]" )
message( STATUS "  MULTIO_LIB       : [$ENV{MULTIO_LIB}]" )
message( STATUS "  EMOSLIB          : [$ENV{EMOSLIB}]" )
message( STATUS "  NETCDF_DIR       : [$ENV{NETCDF_DIR}]" )

# This is done for backwards compatibility. Once it's not needed we can just
# leverage transient dependencies of the ifs library.
#if( NOT TARGET ifs )
link_libraries( $ENV{ATLAS_FORTRAN_LIB} $ENV{ECCODES_LIB} $ENV{MULTIO_LIB} $ENV{EMOSLIB} -L$ENV{NETCDF_DIR}/lib -lnetcdff ${OOPS_IFS_BUILD}/_odb_glue.o )
#endif()

###############################################################################
# build OOPS IFS plugin

include_directories( ${CMAKE_CURRENT_SOURCE_DIR}/src )

include( oops_compiler_flags )

add_subdirectory( src )
add_subdirectory( mains )
add_subdirectory( test )

###############################################################################
# final

# prepares a tar.gz of your sources and/or binaries
ecbuild_install_project( NAME oops_ifs )

# print the summary of the configuration
ecbuild_print_summary()
