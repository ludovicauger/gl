function(hm_add_library)
  set(options Fortran C)
  set(one_value_args
    TARGET
    NAME)
  set(multi_value_args
    SOURCES
    TARGET_INCLUDE_PUBLIC
    TARGET_INCLUDE_PRIVATE
    TARGET_DEPENDS
    TARGET_DEPENDS_PUBLIC)
  cmake_parse_arguments(
    ARG
    "${options}"
    "${one_value_args}"
    "${multi_value_args}"
    ${ARGN})

  if(ARG_Fortran)
    set(lang "Fortran")
  elseif(ARG_C)
    set(lang "C")
  else()
    set(lang "Fortran") # Build a Fortran lib by default
  endif()

  add_library(${ARG_TARGET} STATIC ${ARG_SOURCES})

  set_target_properties(${ARG_TARGET} PROPERTIES
    OUTPUT_NAME ${ARG_NAME}
    Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${ARG_NAME}-mod)

  list(FIND ARG_TARGET_INCLUDE_PUBLIC interface HAS_INTERFACES)
  if(HAS_INTERFACES EQUAL -1)
    set(HAS_INTERFACES 0)
  else()
    set(HAS_INTERFACES 1)
  endif()
  list(TRANSFORM
    ARG_TARGET_INCLUDE_PUBLIC PREPEND "${CMAKE_CURRENT_SOURCE_DIR}/"
    OUTPUT_VARIABLE ARG_TARGET_INCLUDE_PUBLIC)
  list(TRANSFORM
    ARG_TARGET_INCLUDE_PUBLIC PREPEND "$<BUILD_INTERFACE:"
    OUTPUT_VARIABLE ARG_TARGET_INCLUDE_PUBLIC)
  list(TRANSFORM
    ARG_TARGET_INCLUDE_PUBLIC APPEND  ">"
    OUTPUT_VARIABLE ARG_TARGET_INCLUDE_PUBLIC)

  hm_get_json_compiler_flags(${lang} DEFS  CONFIG ${PROJECT_CONFIG} KEY ${ARG_NAME} AS compile_definitions)
  hm_get_json_compiler_flags(${lang} FLAGS CONFIG ${PROJECT_CONFIG} KEY ${ARG_NAME} AS compile_flags)
  target_compile_definitions(${ARG_TARGET} PRIVATE ${compile_definitions})
  target_compile_options(${ARG_TARGET} PRIVATE ${compile_flags})
  # Check per-source compile flags after adding per-target compile flags
  foreach(source_path IN LISTS ARG_SOURCES)
    get_filename_component(file "${source_path}" NAME)
    hm_get_json_custom_compiler_flags(CONFIG ${PROJECT_CONFIG} KEY ${file} AS compile_flags)
    if(compile_flags)
      set_property(SOURCE ${source_path} APPEND PROPERTY COMPILE_OPTIONS ${compile_flags})
    endif()
  endforeach()

  target_include_directories(${ARG_TARGET}
    PRIVATE
      ${ARG_TARGET_INCLUDE_PRIVATE}
    PUBLIC
      ${ARG_TARGET_INCLUDE_PUBLIC})

  if(lang STREQUAL "Fortran")
    target_include_directories(${ARG_TARGET}
      PUBLIC
        $<BUILD_INTERFACE:$<TARGET_PROPERTY:${ARG_TARGET},Fortran_MODULE_DIRECTORY>>
        $<INSTALL_INTERFACE:include/${ARG_NAME}-mod>)
  endif()

  target_link_libraries(${ARG_TARGET}
    PRIVATE
      ${ARG_TARGET_DEPENDS})

  target_link_libraries(${ARG_TARGET}
    PUBLIC
      ${ARG_TARGET_DEPENDS_PUBLIC})

  # Any target can use all external dependencies listed in the config file
  if(NOT DEFINED HM_DO_NOT_ADD_DEPENDENCIES)
    hm_add_external_deps(TARGET ${ARG_TARGET} LANG ${lang})
  endif()

  install(TARGETS ${ARG_TARGET} EXPORT ${PROJECT_NAME}-targets ARCHIVE DESTINATION lib)
  if(lang STREQUAL "Fortran")
    install(DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${ARG_NAME}-mod DESTINATION include)
  endif()
  if(HAS_INTERFACES)
    target_include_directories(${ARG_TARGET}
      PUBLIC $<INSTALL_INTERFACE:include/${ARG_NAME}-interface>)
    # Note, the end slash is required to avoid directory nesting.
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/interface/ DESTINATION include/${ARG_NAME}-interface)
  endif()
endfunction()

function(hm_glob)
  set(options Fortran C RECURSE)
  cmake_parse_arguments(
    ARG
    "${options}"
    "SOURCES"
    "DIRS"
    ${ARGN})

  if(ARG_Fortran)
    set(extensions f f90 F F90) # Assuming a case-sensitive file-system
  elseif(ARG_C)
    set(extensions c)
  else()
    message(FATAL_ERROR "Not implemented")
  endif()
  if(ARG_RECURSE)
    set(command GLOB_RECURSE)
  else()
    set(command GLOB)
  endif()

  set(globbing_patterns "")
  foreach(directory IN LISTS ARG_DIRS)
    if(IS_ABSOLUTE "${directory}")
      set(path_to_check "${directory}")
    else()
      set(path_to_check "${CMAKE_CURRENT_SOURCE_DIR}/${directory}")
    endif()
    if(EXISTS "${path_to_check}" AND IS_DIRECTORY "${path_to_check}")
      foreach(extension IN LISTS extensions)
        list(APPEND globbing_patterns "${directory}/*.${extension}")
      endforeach()
    else()
      message(FATAL_ERROR "Can not find: ${path_to_check}")
    endif()
  endforeach()
  file(
    ${command} sources
    LIST_DIRECTORIES false
    ${globbing_patterns})
  set(${ARG_SOURCES} ${sources} PARENT_SCOPE)
endfunction()

function(hm_filter)
  set(one_value_args
    MATCHED_SOURCES
    MISMATCHED_SOURCES)
  set(multi_value_args
    SOURCES
    FILTER_BY)
  cmake_parse_arguments(
    ARG
    ""
    "${one_value_args}"
    "${multi_value_args}"
    ${ARGN})

  set(matched_src "")
  set(missed_src  "")
  foreach(source_file_path IN LISTS ARG_SOURCES)
    get_filename_component(source_file ${source_file_path} NAME)
    if(source_file IN_LIST ARG_FILTER_BY)
      list(APPEND matched_src ${source_file_path})
    else()
      list(APPEND missed_src  ${source_file_path})
    endif()
  endforeach()

  set(${ARG_MATCHED_SOURCES}    ${matched_src} PARENT_SCOPE)
  set(${ARG_MISMATCHED_SOURCES} ${missed_src}  PARENT_SCOPE)
endfunction()

function(hm_list_generated_interfaces)
  set(options SURFEX QUIET SILENT)
  set(one_value_args
    INTERFACES)
  set(multi_value_args
    SOURCES)
  cmake_parse_arguments(
    ARG
    "${options}"
    "${one_value_args}"
    "${multi_value_args}"
    ${ARGN})

  if(ARG_SURFEX)
    set(generator "surfex_make_intfbl.pl")
  else()
    set(generator "make_intfbl.pl")
  endif()
  if(ARG_SILENT)
    set(silent >> /dev/null 2>&1)
  endif()

  set(makeup_dir "${UTIL_DIR}/makeup")

  set(all_generated_interfaces "")
  set(detected_interfaces 0)
  set(generated_interfaces_dir "${CMAKE_CURRENT_BINARY_DIR}/generated_interfaces/")

  file(MAKE_DIRECTORY ${generated_interfaces_dir})
  set(ENV LOC_INTFBDIR=${generated_interfaces_dir} INTFBDIR=${generated_interfaces_dir})
  foreach(source_file IN LISTS ARG_SOURCES)
    find_top_level_routines("${source_file}" top_level_routines ${ARG_QUIET})

    list(LENGTH top_level_routines num_routines)
    math(EXPR detected_interfaces "${detected_interfaces} + ${num_routines}")
    if(num_routines GREATER 0)
      set(generated_interfaces "")
      foreach(routine IN LISTS top_level_routines)
        string(TOLOWER "${routine}" routine)
        if(ARG_SURFEX)
          set(output_file "modisfx_${routine}.F90")
        else()
          set(output_file "${routine}.intfb.h")
        endif()
        list(APPEND generated_interfaces "${generated_interfaces_dir}/${output_file}")
      endforeach(routine)
      add_custom_command(
        OUTPUT ${generated_interfaces}
        COMMAND ${ENV} perl -I${makeup_dir} ${makeup_dir}/${generator} ${source_file} ${silent}
        DEPENDS ${source_file}
        WORKING_DIRECTORY ${generated_interfaces_dir}
        VERBATIM
      )
      list(APPEND all_generated_interfaces "${generated_interfaces}")
    endif()
  endforeach(source_file)

  list(LENGTH ARG_SOURCES num_sources)
  message(STATUS "Parsed ${num_sources} source files, ${detected_interfaces} interface blocks will be generated")

  set(${ARG_INTERFACES} ${all_generated_interfaces} PARENT_SCOPE)
endfunction()
