cmake_minimum_required(VERSION 3.19)

project(gl-tool
  LANGUAGES C Fortran)

foreach(lang IN ITEMS Fortran)
  set(CMAKE_${lang}_FLAGS_RELEASE_INIT "" CACHE INTERNAL "Suppress CMake defaults" FORCE)
  set(CMAKE_${lang}_FLAGS_RELEASE      "" CACHE INTERNAL "Suppress CMake defaults" FORCE)
  set(CMAKE_${lang}_FLAGS              "" CACHE INTERNAL "Suppress CMake defaults" FORCE)
endforeach()

set(CMAKE_MODULE_PATH ${CMAKE_SOURCE_DIR}/cmake)

include(hmAuxiliaryFunctions)
include(hmJSONconfig)
include(hmDependencies)

set(CONFIG_FILE "${CMAKE_CURRENT_SOURCE_DIR}/config/config.${CMAKE_Fortran_COMPILER_ID}.json"
  CACHE FILEPATH "Configuration file for the build")
if(EXISTS ${CONFIG_FILE} AND NOT IS_DIRECTORY ${CONFIG_FILE})
  message(STATUS "Using ${CONFIG_FILE}")
  file(READ ${CONFIG_FILE} PROJECT_CONFIG)
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${CONFIG_FILE})
else()
  message(FATAL_ERROR "Unable to load config ${CONFIG_FILE}")
endif()

hm_get_json_configure_options(CONFIG ${PROJECT_CONFIG})
hm_get_json_linker_flags(CONFIG ${PROJECT_CONFIG} AS link_options)

if(CONFIG_USE_ALADIN)
  if (CONFIG_USE_IAL)
    set(IAL_ROOT ${CONFIG_IAL_ROOT})
    find_package(IAL REQUIRED NO_MODULE)
    file(READ "${IAL_JSON_BUILD_ENV_DIR}/IALBuildEnv.json" IAL_BUILD_ENV)
    hm_merge_dependencies(PROJECT_CONFIG IAL_BUILD_ENV)
  else()
    find_package(harmonie 49 REQUIRED NO_MODULE)
    file(READ "${HARMONIE_JSON_BUILD_ENV_DIR}/harmonieBuildEnv.json" HARMONIE_BUILD_ENV)
    hm_merge_dependencies(PROJECT_CONFIG HARMONIE_BUILD_ENV) 
  endif()
endif() 

hm_find_all_dependencies(PROJECT_CONFIG)

hm_get_json_linker_flags(CONFIG ${PROJECT_CONFIG} AS link_options)

# Check for the eccodes' LocalConcepts bug
if(CONFIG_CHECK_PREFERLOCALCONCEPTS_BUG)
  find_program(CODES_INFO_EXE    codes_info   REQUIRED)
  find_program(CODES_SET_EXE     grib_set     REQUIRED)
  find_program(CODES_COMAPRE_EXE grib_compare REQUIRED)

  execute_process(
    COMMAND ${CODES_INFO_EXE} "-v"
    RESULT_VARIABLE CODES_RES
    OUTPUT_VARIABLE CODES_VER
    ERROR_VARIABLE  CODES_ERR)
  if(NOT CODES_RES EQUAL 0)
    message(FATAL_ERROR "Unable to determine eccodes version:\n${CODES_ERR}")
  endif()

  message(STATUS "Compiling gl with eccodes version ${CODES_VER}")
  if(CODES_VER VERSION_GREATER_EQUAL 2.20)
    set(ECCODES_EXTRA_DEFS "ECCODES_VERSION=${CODES_VER}")

    execute_process(
      COMMAND ${CODES_SET_EXE}
        -s "preferLocalConcepts=1,shortName=tp"
        ${CMAKE_CURRENT_SOURCE_DIR}/test/sample.grib2
        ${CMAKE_CURRENT_BINARY_DIR}/sample_out_1.grib2
      RESULT_VARIABLE CODES_RES
      ERROR_VARIABLE  CODES_ERR
      OUTPUT_QUIET)
    if(NOT CODES_RES EQUAL 0)
      message(FATAL_ERROR "Unable to execute grib_set:\n${CODES_ERR}")
    endif()

    execute_process(
      COMMAND ${CODES_COMAPRE_EXE}
        ${CMAKE_CURRENT_SOURCE_DIR}/test/sample.grib2
        ${CMAKE_CURRENT_BINARY_DIR}/sample_out_1.grib2
      RESULT_VARIABLE CODES_RES
      OUTPUT_QUIET
      ERROR_QUIET)

    IF(NOT CODES_RES EQUAL 0)
      message(STATUS "Found eccodes' preferLocalConcepts bug, setting -DECCODES_LOCALCONCEPT_BUG")
      list(APPEND ECCODES_EXTRA_DEFS "ECCODES_LOCALCONCEPT_BUG")
    else()
      message(STATUS "Eccodes does not seem to be affected by the preferLocalConcepts bug")
    endif()
  endif()
else()
  set(ECCODES_EXTRA_DEFS "")
endif(CONFIG_CHECK_PREFERLOCALCONCEPTS_BUG)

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
  NO_INSTALL
  TARGET gl-static
  NAME "gl"
  SOURCES
    ${GL_SRC}
  TARGET_INCLUDE_PUBLIC
    inc)
target_compile_definitions(gl-static PUBLIC ${ECCODES_EXTRA_DEFS})
if(CONFIG_USE_ALADIN)
  if (CONFIG_USE_IAL)
    set(AUXLIB_PREFIX "IAL")
  else()
    set(AUXLIB_PREFIX "harmonie")
  endif()
  target_compile_definitions(gl-static PUBLIC "ALADIN")
  target_link_libraries(gl-static PUBLIC
    ${AUXLIB_PREFIX}::ifsaux-static
    ${AUXLIB_PREFIX}::biper-static
    ${AUXLIB_PREFIX}::etrans-static
    ${AUXLIB_PREFIX}::trans-static
    ${AUXLIB_PREFIX}::algor-static
    ${AUXLIB_PREFIX}::surfex-static
    ${AUXLIB_PREFIX}::surfex-core-static
    ${AUXLIB_PREFIX}::arpifs-module-static
    )
  if(CONFIG_USE_FFTW)
    target_link_libraries(gl-static PRIVATE
    ${AUXLIB_PREFIX}::ecfftw-static)
  endif()
endif()
if(CONFIG_USE_NETCDF)
  target_compile_definitions(gl-static PUBLIC "USE_NETCDF")
endif()
if(NOT CMAKE_GENERATOR STREQUAL "Ninja")
  set_property(TARGET gl-static PROPERTY Fortran_PREPROCESS ON)
endif()

hm_get_json_array(CONFIG ${PROJECT_CONFIG} KEY "programs" AS PROGRAMS)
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

  hm_get_json_compiler_flags(Fortran DEFS  CONFIG ${PROJECT_CONFIG} KEY "${prg_name}" AS compile_definitions)
  hm_get_json_compiler_flags(Fortran FLAGS CONFIG ${PROJECT_CONFIG} KEY "${prg_name}" AS compile_flags)
  target_compile_definitions(${prg_name} PRIVATE ${compile_definitions})
  target_compile_options    (${prg_name} PRIVATE ${compile_flags})

  target_link_libraries(${prg_name} PRIVATE gl-static)
  target_link_options(${prg_name} PRIVATE ${link_options})
  hm_add_external_deps(TARGET ${prg_name} LANG Fortran)

  install(TARGETS ${prg_name} DESTINATION bin)
endforeach()

