cmake_minimum_required(VERSION 3.3.2 FATAL_ERROR)

project(odb C Fortran)

set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_CURRENT_SOURCE_DIR}/cmake"
  "${CMAKE_CURRENT_SOURCE_DIR}/../ecbuild/cmake")

if(NOT PROJECT_NAME STREQUAL CMAKE_PROJECT_NAME)
  set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_CURRENT_SOURCE_DIR}/cmake" PARENT_SCOPE)
endif()

include(ecbuild_system NO_POLICY_SCOPE)

ecbuild_requires_macro_version(2.6)

ecbuild_enable_fortran(REQUIRED MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/module)

if(DEFINED IFS_SHARED_LIBS)
  set(ODB_SHARED_LIBS_DEFAULT ${IFS_SHARED_LIBS})
else()
  set(ODB_SHARED_LIBS_DEFAULT ${BUILD_SHARED_LIBS})
endif()

ecbuild_add_option(FEATURE ODB_SHARED_LIBS
  DESCRIPTION "Build ODB project using shared libraries (overrides BUILD_SHARED_LIBS)"
  DEFAULT ${ODB_SHARED_LIBS_DEFAULT}
  ADVANCED)

if(HAVE_ODB_SHARED_LIBS)
  set(ODB_LIBS_TYPE SHARED)
else()
  set(ODB_LIBS_TYPE STATIC)
endif()

if(CMAKE_PROJECT_NAME MATCHES "ifs")
  set(CMAKE_C_FLAGS_${CMAKE_BUILD_TYPE_CAPS} "${IFS_C_FLAGS} ${IFS_C_FLAGS_${CMAKE_BUILD_TYPE_CAPS}}")
  set(CMAKE_Fortran_FLAGS_${CMAKE_BUILD_TYPE_CAPS} "${IFS_Fortran_FLAGS} ${IFS_Fortran_FLAGS_${CMAKE_BUILD_TYPE_CAPS}}")
endif()

if(CMAKE_SYSTEM_NAME MATCHES "Linux")
  add_definitions(-DLINUX)
elseif(CMAKE_SYSTEM_NAME MATCHES "Darwin")
  add_definitions(-DLINUX -DDARWIN)
endif()

if(EC_LITTLE_ENDIAN)
  add_definitions(-DLITTLE)
endif()

find_package(Dl REQUIRED)
find_package(PythonInterp REQUIRED)

find_program(ODB_AR NAMES sxar ar)
find_program(ODB_GZIP NAMES gzip)
find_program(ODB_GUNZIP NAMES gunzip)

ecbuild_declare_project()

set(ODB_LIBRARIES libodb)
set(ODB_INCLUDE_DIRS ${CMAKE_CURRENT_SOURCE_DIR}/include ${CMAKE_CURRENT_SOURCE_DIR}/interface)
set(ODB_CMAKE_DIR ${CMAKE_CURRENT_LIST_DIR}/cmake CACHE INTERNAL "Directory with ODB/CMake modules")
set(ODB_TPLS ${ODB_TPLS} Dl)
set(ODB_COMPILER "odb98.x" CACHE STRING "Path to ODB/SQL compiler executable (for cross-compilation)")

# ----------------------------------------------------------------------------

ecbuild_generate_yy(YYPREFIX yy YACC yacc LEX lex YACC_TARGET y.tab
  SOURCE_DIR compiler DEPENDANT cmd.c odb98.c)

ecbuild_add_library( TARGET odbsqlcompiler
  TYPE ${ODB_LIBS_TYPE}
  SOURCES
      compiler/cmd.c
      compiler/copyfile.c
      compiler/defines.c
      compiler/genc.c
      compiler/list.c
      compiler/regex.c
      compiler/tree.c
      ${CMAKE_CURRENT_BINARY_DIR}/lex.c
      ${CMAKE_CURRENT_BINARY_DIR}/y.tab.c
  PUBLIC_INCLUDES
      $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}> # y.tab.h (generated)
  PRIVATE_INCLUDES compiler
  LIBS ${ODB_LIBRARIES}
)

ecbuild_add_executable(TARGET odb98.x
  SOURCES compiler/odb98.c
  LIBS odbsqlcompiler
  LINKER_LANGUAGE Fortran)

set_property(TARGET odb98.x PROPERTY SERIAL TRUE)

# ----------------------------------------------------------------------------

ecbuild_add_library( TARGET odbdummy
  TYPE STATIC
  SOURCES lib/Dummies.c
          lib/Codb_set_entrypoint.c
          lib/Ctxprint.F90
          lib/Dummyprofile_newio.c
          aux/memory.c
  PRIVATE_INCLUDES include
  LIBS ifsaux )

# ----------------------------------------------------------------------------

ecbuild_add_library( TARGET libodb OUTPUT_NAME odb

  TYPE ${ODB_LIBS_TYPE}

  SOURCES_GLOB

      aux/*
      lib/*
      module/*

  SOURCES_EXCLUDE_REGEX

      # FIXME: remove deprecated client/server code

      aux/odbi_client.c
      aux/odbi_common.c
      aux/odbi_direct.c
      aux/odbi_server.c
      aux/odbi_shared.c

      # exclude odbdummy sources

      lib/Dummies.c
      lib/Codb_set_entrypoint.c
      lib/Ctxprint.F90
      lib/Dummyprofile_newio.c

      # exclude odbport sources

      module/b2o*
      module/binterpol.F90
      # module/bufr_mod.F90 # causes cyclic dependency between ifs, satrad and odbport
      module/datstat.F90
      module/getval_module.F90
      module/init_module.F90
      module/merge_model_info.F90
      module/odb1.F90
      module/odb2.F90
      module/odbi_ralt.F90
      module/odbmap_reportype.F90
      module/varindex_module.F90

  PUBLIC_INCLUDES
      $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
      $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/interface>

  PRIVATE_INCLUDES
      ${ODB_API_INCLUDE_DIRS} # for odb/module/odb2_dbase_mod.F90 (only temporarily)

  DEFINITIONS
      _ABI64       # for odb/lib/twindow.c
      HAS_NETCDF=0 # for odb/include/codb_netcdf.h
      NO_CURSES    # for odb/aux/{curses,odbcalc}.c

  LIBS
      ifsaux
      odbdummy
      ${DL_LIBRARIES}
      ${ODB_API_LIBRARIES} # for odb/module/odb2_dbase_mod.F90 (only temporarily)
)

# ----------------------------------------------------------------------------

include(odb_set_environment)

odb_set_environment(ODB_ENVIRONMENT ROOT ${CMAKE_BINARY_DIR})
odb_set_environment(ODB_INSTALL_ENVIRONMENT ROOT ${CMAKE_INSTALL_PREFIX})
odb_set_environment(ODB_PKGCONFIG_ENVIRONMENT ROOT \\\${prefix})

set(_odb_pkgconfig_vars)

foreach(_pair ${ODB_PKGCONFIG_ENVIRONMENT})
  string(REGEX MATCH "^[^=]+" _name ${_pair})
  string(REGEX REPLACE "${_name}=" "" _value ${_pair})
  list(APPEND _odb_pkgconfig_vars ${_name})
  set(${_name} ${_value})
endforeach()

ecbuild_pkgconfig(URL "https://software.ecmwf.int/wiki/display/ODB"
  DESCRIPTION "A hierarchical, MPI-parallel database for observational data"
  VARIABLES ${_odb_pkgconfig_vars})

ecbuild_install_project(NAME ${PROJECT_NAME})

ecbuild_print_summary()
