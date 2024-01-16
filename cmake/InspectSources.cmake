function(tidy_source source_list_name)
  set(source ${${source_list_name}})

  # Remove comments and unwanted spaces
  set(result "")
  foreach(line ${source})
    string(REGEX REPLACE "!.*$" "" line "${line}")

    string(STRIP "${line}" line)
    string(TOUPPER "${line}" line)

    string(LENGTH "${line}" line_length)
    if(line_length GREATER 0)
      list(APPEND result ${line})
    endif()
  endforeach(line)
  set(source ${result} PARENT_SCOPE)
endfunction(tidy_source)

function(join_lines source_list_name)
  set(source ${${source_list_name}})

  # Join split lines
  set(result "")
  set(restored_line "")

  foreach(line ${source})
    string(REGEX MATCH "&$" match "${line}")
    string(REGEX REPLACE "&$" "" line "${line}")
    string(REGEX REPLACE "^&" "" line "${line}")

    set(restored_line "${restored_line} ${line}")
    if(NOT match)
      string(STRIP "${restored_line}" restored_line)
      list(APPEND result ${restored_line})
      set(restored_line "")
    endif()
  endforeach(line)
  set(source ${result} PARENT_SCOPE)
endfunction(join_lines)

function(prepare_input file_name_arg_name output)
  # Read file and prepare it for processing
  set(file_name ${${file_name_arg_name}})

  set(program    "[pP][rR][oO][gG][rR][aA][mM]")
  set(submodule  "[sS][uU][bB][mM][oO][dD][uU][lL][eE]")
  set(module     "[mM][oO][dD][uU][lL][eE]")
  set(subroutine "[sS][uU][bB][rR][oO][uU][tT][iI][nN][eE]")
  set(function   "[fF][uU][nN][cC][tT][iI][oO][nN]")
  set(end        "[eE][nN][dD]")
  file(STRINGS ${file_name} source REGEX
    "^[ \t]*(${end})?[ \t]*(${program}|${module}|${submodule}|${subroutine}|${function})")

  #file(READ ${file_name} source)
  #string(REGEX REPLACE ";" "@@@COMMA@@@" source "${source}")
  #string(REGEX REPLACE "\r?\n" ";" source "${source}")

  # Replace square brackets since they have a special meaning in cmake
  string(REGEX REPLACE "\\[" "@@@LBRA@@@" source "${source}")
  string(REGEX REPLACE "\\]" "@@@RBRA@@@" source "${source}")

  tidy_source(source)
  #join_lines(source)

  set(${output} ${source} PARENT_SCOPE)
endfunction(prepare_input)

function(list_top_level_routines file_name output modules has_main_program)
  # Get list of top-level routines

  #message(STATUS "Inspecting ${file_name}")
  prepare_input(file_name source)

  set(current_unit "")
  set(current_unit_name "")
  set(inside FALSE)

  set(top_level_routines "")
  set(found_modules "")
  set(found_main_program FALSE)
  foreach(line ${source})
    # A special case for Fortran submodules since they use different naming syntax
    string(REGEX MATCH "^(SUBMODULE)[ \t]+\\([A-Z0-9_]+\\)[ \t]+([A-Z0-9_]+)" match "${line}")
    if(NOT match)
      string(REGEX MATCH "^(PROGRAM|MODULE|SUBROUTINE|FUNCTION)[ \t]+([A-Z0-9_]+)" match "${line}")
    endif()
    if(match)
      if(NOT inside)
        set(current_unit ${CMAKE_MATCH_1})
        set(current_unit_name ${CMAKE_MATCH_2})
        set(inside TRUE)
      endif()
    else()
      string(REGEX MATCH "^END[ \t]*${current_unit}[ \t]+${current_unit_name}$" match_end "${line}")
      #string(REGEX MATCH "^END[ \t]*${current_unit}" match_end "${line}")
      if(match_end)
        set(inside FALSE)
        if(NOT (current_unit MATCHES "(MODULE|PROGRAM)"))
          string(TOLOWER "${current_unit_name}" current_unit_name)
          list(APPEND top_level_routines "${current_unit_name}")
        endif()
        if(current_unit MATCHES "MODULE")
          list(APPEND found_modules "${current_unit_name}")
        endif()
        if(current_unit MATCHES "PROGRAM")
          set(found_main_program TRUE)
        endif()
      endif()
    endif()
  endforeach(line)

  if(inside)
    message(FATAL_ERROR "[${file_name}] Unable to find: END ${current_unit} ${current_unit_name}")
  endif()

  set(${output} "${top_level_routines}" PARENT_SCOPE)
  set(${modules} "${found_modules}" PARENT_SCOPE)
  set(${has_main_program} "${found_main_program}" PARENT_SCOPE)
endfunction(list_top_level_routines)

function(find_top_level_routines file quiet)
  list_top_level_routines(${file} top_level_routines modules has_main_program)
  foreach(item IN LISTS modules)
    string(REGEX MATCH "^MOD[IE]_[A-Z0-9_]+" match "${item}")
    if(match)
      set(top_level_routines "")
    endif()
  endforeach(item)

  list(LENGTH top_level_routines num_routines)
  if(num_routines GREATER 0)
    math(EXPR num_routines "${num_routines} - 1")
    foreach(item RANGE "${num_routines}")
      list(GET top_level_routines  ${item} current_naked_routines)

      if(NOT quiet)
        message(STATUS "${file}: ${current_naked_routines}")
      endif()
    endforeach(item)
  endif()

  if(ARGC GREATER 1)
    set(${ARGV1} "${top_level_routines}" PARENT_SCOPE)
  endif()
endfunction(find_top_level_routines)
