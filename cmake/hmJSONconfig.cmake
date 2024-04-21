function(hm_get_json_array)
  set(one_value_args AS CONFIG KEY)
  cmake_parse_arguments(
    ARG
    ""
    "${one_value_args}"
    ""
    ${ARGN})

  string(JSON value_type TYPE  "${ARG_CONFIG}" "${ARG_KEY}")
  if(value_type STREQUAL "ARRAY")
    set(value "")

    string(JSON len LENGTH "${ARG_CONFIG}" "${ARG_KEY}")
    math(EXPR stop "${len} - 1")
    foreach(i RANGE ${stop})
      string(JSON curr_value GET  "${ARG_CONFIG}" "${ARG_KEY}" ${i})
      string(JSON curr_type  TYPE "${ARG_CONFIG}" "${ARG_KEY}" ${i})
      if(curr_type STREQUAL "STRING")
        restore_env(curr_value)
      endif()
      list(APPEND value "${curr_value}")
    endforeach()
  else()
    string(JSON value GET  "${ARG_CONFIG}" "${ARG_KEY}")
    restore_env(value)
  endif()

  set(${ARG_AS} ${value} PARENT_SCOPE)
endfunction()

function(hm_get_json_compiler_flags)
  set(options Fortran C DEFS FLAGS)
  set(one_value_args AS CONFIG KEY)
  cmake_parse_arguments(
    ARG
    "${options}"
    "${one_value_args}"
    ""
    ${ARGN})
  hm_get_json_compiler_flags_internal(${ARGN})
  set(out_general  "${${ARG_AS}}")
  hm_get_json_compiler_flags_internal(${ARGN} PRECISION ${CONFIG_PRECISION})
  set(out_specific "${${ARG_AS}}")
  set(${ARG_AS} "${out_general};${out_specific}" PARENT_SCOPE)
endfunction()

function(hm_get_json_compiler_flags_internal)
  set(options Fortran C DEFS FLAGS)
  set(one_value_args AS CONFIG KEY PRECISION)
  cmake_parse_arguments(
    ARG
    "${options}"
    "${one_value_args}"
    ""
    ${ARGN})
  if(ARG_DEFS)
    set(key_init "defs")
  elseif(ARG_FLAGS)
    set(key_init "flags")
  else()
    message(FATAL_ERROR "Compiler option type is not selected: FLAGS | DEFS")
  endif()

  if(ARG_Fortran)
    set(key_end "fortran")
  elseif(ARG_C)
    set(key_end "c")
  else()
    message(FATAL_ERROR "Language is not selected: Fortran | C")
  endif()

  if(ARG_PRECISION)
    set(section "compile_${ARG_PRECISION}")
  else()
    set(section "compile")
  endif()

  string(JSON len LENGTH "${ARG_CONFIG}" "${section}")
  math(EXPR stop "${len} - 1")
  foreach(i RANGE ${stop})
    string(JSON project GET "${ARG_CONFIG}" "${section}" ${i} "project")
    if(NOT project) # Global compile options and definitions
      set(global_options ${i})
    elseif(ARG_KEY STREQUAL project OR ARG_KEY MATCHES "${project}-.*")
      set(current_target_options ${i})
    endif()
  endforeach()

  # Check if only current target options should be applied
  if(current_target_options)
    string(JSON only_target_options ERROR_VARIABLE err GET "${ARG_CONFIG}" "${section}" ${current_target_options} "exclusive_${key_init}")
  endif()

  if(NOT only_target_options)
    set(indices ${global_options} ${current_target_options})
  else()
    set(indices ${current_target_options})
  endif()

  foreach(i IN LISTS indices)
    string(JSON curr_type ERROR_VARIABLE err TYPE "${ARG_CONFIG}" "${section}" ${i} "${key_init}_${key_end}")
    if(NOT curr_type)
      continue() # No such option provided in the config
    endif()

    if(curr_type STREQUAL "OBJECT")
      string(JSON json_opts ERROR_VARIABLE err GET "${ARG_CONFIG}" "${section}" ${i} "${key_init}_${key_end}" "any")
      if(json_opts)
        hm_get_json_array(CONFIG "{\"x\":${json_opts}}" KEY "x" AS flags_common)
      endif()

      string(TOLOWER "${CMAKE_BUILD_TYPE}" build_type)
      if(build_type)
        string(JSON json_opts ERROR_VARIABLE err GET "${ARG_CONFIG}" "${section}" ${i} "${key_init}_${key_end}" "${build_type}")
        if(json_opts)
          hm_get_json_array(CONFIG "{\"x\":${json_opts}}" KEY "x" AS flags_build_type)
        endif()
      endif()
      set(flags "${flags_common};${flags_build_type}")
    elseif(curr_type STREQUAL "ARRAY")
      string(JSON json_opts GET "${ARG_CONFIG}" "${section}" ${i} "${key_init}_${key_end}")
      hm_get_json_array(CONFIG "{\"x\":${json_opts}}" KEY "x" AS flags)
    elseif(curr_type STREQUAL "STRING" OR curr_type STREQUAL "NULL")
      string(JSON flags     GET "${ARG_CONFIG}" "${section}" ${i} "${key_init}_${key_end}")
    else()
      message(FATAL_ERROR "Unable to extract compile options from JSON ${curr_type}")
    endif()
    set(result "${result};${flags}")
  endforeach()

  message(DEBUG "${ARG_KEY}: ${result}")

  set(${ARG_AS} ${result} PARENT_SCOPE)
endfunction()

function(hm_get_json_linker_flags)
  set(one_value_args AS CONFIG)
  cmake_parse_arguments(
    ARG
    ""
    "${one_value_args}"
    ""
    ${ARGN})

  string(JSON curr_type ERROR_VARIABLE err TYPE "${ARG_CONFIG}" "link")
  if(NOT curr_type)
    set(flags "")
  else()
    if(curr_type STREQUAL "ARRAY")
      hm_get_json_array(CONFIG "${ARG_CONFIG}" KEY "link" AS flags)
    else()
      message(FATAL_ERROR "Unable to extract link options from JSON ${curr_type}")
    endif()
  endif()

  set(${ARG_AS} ${flags} PARENT_SCOPE)
endfunction()

function(hm_get_json_custom_compiler_flags)
  set(one_value_args AS CONFIG KEY)
  cmake_parse_arguments(
    ARG
    ""
    "${one_value_args}"
    ""
    ${ARGN})

  set(flags "")
  string(JSON custom_compile_type ERROR_VARIABLE err TYPE "${ARG_CONFIG}" "custom_compile")
  if(custom_compile_type)
    if(custom_compile_type STREQUAL "OBJECT")
      string(JSON has_flags ERROR_VARIABLE err TYPE "${ARG_CONFIG}" "custom_compile" "${ARG_KEY}")
      if(has_flags)
        string(JSON custom_compile GET "${ARG_CONFIG}" "custom_compile")
        hm_get_json_array(CONFIG "${custom_compile}" KEY "${ARG_KEY}" AS flags)
        message(STATUS "Compiling ${ARG_KEY} with ${flags}")
      endif()
    else()
      message(FATAL_ERROR "Unable to extract custom compile options from JSON ${curr_type}")
    endif()
  endif()

  set(${ARG_AS} ${flags} PARENT_SCOPE)
endfunction()

function(hm_get_json_configure_options)
  set(one_value_args CONFIG)
  cmake_parse_arguments(
    ARG
    ""
    "${one_value_args}"
    ""
    ${ARGN})

  string(JSON configure_type ERROR_VARIABLE err TYPE "${ARG_CONFIG}" "configure")
  if(configure_type AND configure_type STREQUAL "OBJECT")
    set(value "")

    string(JSON len LENGTH "${ARG_CONFIG}" "configure")
    math(EXPR stop "${len} - 1")
    foreach(i RANGE ${stop})
      string(JSON curr_name  MEMBER "${ARG_CONFIG}" "configure" ${i})
      string(JSON curr_value GET    "${ARG_CONFIG}" "configure" "${curr_name}")
      string(JSON curr_type  TYPE   "${ARG_CONFIG}" "configure" "${curr_name}")
      if(curr_type STREQUAL "BOOLEAN")
        string(TOUPPER "${curr_name}" curr_name_u)
        set(CONFIG_${curr_name_u} ${curr_value} CACHE BOOL "JSON config: configure/${curr_name}" FORCE)
        message(STATUS "CONFIG_${curr_name_u} ${curr_value}")
      elseif(curr_type STREQUAL "STRING")
        string(TOUPPER "${curr_name}" curr_name_u)
        restore_env(curr_value)
        set(CONFIG_${curr_name_u} ${curr_value} CACHE STRING "JSON config: configure/${curr_name}" FORCE)
        message(STATUS "CONFIG_${curr_name_u} ${curr_value}")
      else()
        message(FATAL_ERROR "Unexpected configure option ${curr_type}")
      endif()
      list(APPEND value "${curr_value}")
    endforeach()
  endif()
endfunction()

function(restore_env arg_from_json_str)
  set(input ${${arg_from_json_str}})

  string(REGEX MATCH   "ENV{([A-Za-z0-9_]+)}" curr_env "${input}")
  string(REPLACE "\$ENV{${CMAKE_MATCH_1}}"  "$ENV{${CMAKE_MATCH_1}}" res "${input}")
  set(${arg_from_json_str} ${res} PARENT_SCOPE)
endfunction()

