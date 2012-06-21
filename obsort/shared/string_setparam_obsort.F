      SUBROUTINE string_setparam_obsort(
     $     log_io, symbol_name, string_value, error_code)


      USE YOMSTDIN , ONLY : IFS_FILE ,MAP_FILE ,PS_MACROS

      implicit none

      integer,       intent(in)  :: log_io
      character*(*), intent(in)  :: symbol_name
      character*(*), intent(in)  :: string_value
      integer,       intent(out) :: error_code
! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "expand_string.h"
      END INTERFACE

      error_code = 0

      select case (symbol_name)
      case ('IFS_FILE', 'ifs_file')
         IFS_FILE = string_value
      case ('MAP_FILE', 'map_file')
         MAP_FILE = string_value
      case ('PS_MACRO_1', 'ps_macro_1')
         PS_MACROS(1) = string_value
      case ('PS_MACRO_2', 'ps_macro_2')
         PS_MACROS(2) = string_value
      case default
         write(log_io,*)
     $        'STRING_SETPARAM_OBSORT: Unrecognized variable "'//
     $        symbol_name//'"'
         error_code = -1
         return
      end select

      write(log_io,'(1x,a)')
     $     'STRING_SETPARAM_OBSORT: Variable '//
     $     symbol_name//' set to "'//
     $     trim(string_value)//'"'

      END SUBROUTINE string_setparam_obsort


