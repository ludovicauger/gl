cmake_minimum_required(VERSION 3.19)

project(gl-tool
  LANGUAGES Fortran)

foreach(lang IN ITEMS Fortran)
  set(CMAKE_${lang}_FLAGS_RELEASE_INIT "" CACHE INTERNAL "Suppress CMake defaults" FORCE)
  set(CMAKE_${lang}_FLAGS_RELEASE      "" CACHE INTERNAL "Suppress CMake defaults" FORCE)
  set(CMAKE_${lang}_FLAGS              "" CACHE INTERNAL "Suppress CMake defaults" FORCE)
endforeach()

set(HARMONIE_UTIL_DIR ${CMAKE_SOURCE_DIR}/../)
set(CMAKE_MODULE_PATH ${HARMONIE_UTIL_DIR}/cmake)

include(hmAuxiliaryFunctions)
include(hmJSONconfig)
include(hmDependencies)

set(CONFIG_FILE "${CMAKE_CURRENT_SOURCE_DIR}/config/config.${CMAKE_Fortran_COMPILER_ID}.json"
  CACHE FILEPATH "Configuration file for the build")
if(EXISTS ${CONFIG_FILE} AND NOT IS_DIRECTORY ${CONFIG_FILE})
  message(STATUS "Using ${CONFIG_FILE}")
  file(READ ${CONFIG_FILE} HARMONIE_CONFIG)
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${CONFIG_FILE})
else()
  message(FATAL_ERROR "Unable to load config ${CONFIG_FILE}")
endif()

hm_get_json_configure_options(CONFIG ${HARMONIE_CONFIG})

if(CONFIG_USE_ALADIN)
  find_package(harmonie 46 REQUIRED NO_MODULE)
  file(READ "${HARMONIE_JSON_BUILD_ENV_DIR}/harmonieBuildEnv.json" HARMONIE_BUILD_ENV)
  hm_merge_dependencies(HARMONIE_CONFIG HARMONIE_BUILD_ENV)
endif()

hm_find_all_dependencies(HARMONIE_CONFIG)

set(SOURCE_DIRS clu grb mod sal xtr)
if(CONFIG_USE_ALADIN)
  list(APPEND SOURCE_DIRS "ala")
endif()
if(CONFIG_USE_NETCDF)
  list(APPEND SOURCE_DIRS "netcdf")
endif()

hm_glob(Fortran SOURCES GL_SRC DIRS ${SOURCE_DIRS})

hm_glob(Fortran
  SOURCES GL_PROG
  DIRS
    prg)

hm_add_library(
  TARGET gl-static
  NAME "gl"
  SOURCES
    ${GL_SRC}
  TARGET_INCLUDE_PUBLIC
    inc)
if(CONFIG_USE_ALADIN)
  target_compile_definitions(gl-static PUBLIC "ALADIN")
  target_link_libraries(gl-static PRIVATE
    harmonie::ifsaux-static
    harmonie::biper-static
    harmonie::etrans-static
    harmonie::trans-static
    harmonie::algor-static
    harmonie::surfex-static
    harmonie::surfex-core-static)
endif()
if(CONFIG_USE_NETCDF)
  target_compile_definitions(gl-static PUBLIC "USE_NETCDF")
endif()
if(NOT CMAKE_GENERATOR STREQUAL "Ninja")
  set_property(TARGET gl-static PROPERTY Fortran_PREPROCESS ON)
endif()

hm_get_json_array(CONFIG ${HARMONIE_CONFIG} KEY "programs" AS PROGRAMS)
foreach(item IN LISTS GL_PROG)
  get_filename_component(prg_name ${item} NAME_WE)
  list(FIND PROGRAMS "${prg_name}" should_build)
  if(should_build LESS 0)
   continue() # Skip building if a program is not mentioned in the config file
  endif()
  add_executable(${prg_name} ${item})
  if(NOT CMAKE_GENERATOR STREQUAL "Ninja")
    set_property(TARGET ${prg_name} PROPERTY Fortran_PREPROCESS ON)
  endif()

  hm_get_json_compiler_flags(Fortran DEFS  CONFIG ${HARMONIE_CONFIG} KEY "${prg_name}" AS compile_definitions)
  hm_get_json_compiler_flags(Fortran FLAGS CONFIG ${HARMONIE_CONFIG} KEY "${prg_name}" AS compile_flags)
  target_compile_definitions(${prg_name} PRIVATE ${compile_definitions})
  target_compile_options    (${prg_name} PRIVATE ${compile_flags})

  target_link_libraries(${prg_name} PRIVATE gl-static)
  hm_add_external_deps(TARGET ${prg_name} LANG Fortran)

  install(TARGETS ${prg_name} DESTINATION bin)
endforeach()

