      SUBROUTINE string_setparam_obsort(
     $     log_io, symbol_name, string_value, error_code)


      USE YOMSTDIN , ONLY : IFS_FILE ,MAP_FILE ,PS_MACROS,
     &                      OBSMAP_INPUT, OBSMAP_OUTPUT
      USE strhandler, only : toupper

      implicit none

      integer,       intent(in)  :: log_io
      character(len=*), intent(in)  :: symbol_name
      character(len=*), intent(in)  :: string_value
      integer,       intent(out) :: error_code
! === END OF INTERFACE BLOCK ===
      character(len=len(symbol_name)) LL_symbol_name

      error_code = 0

      LL_symbol_name = symbol_name
      call TOUPPER(LL_symbol_name)

      select case (LL_symbol_name)
      case ('IFS_FILE')
         IFS_FILE = string_value
      case ('MAP_FILE')
         MAP_FILE = string_value
      case ('PS_MACRO_1')
         PS_MACROS(1) = string_value
      case ('PS_MACRO_2')
         PS_MACROS(2) = string_value
      case ('OBSMAP_INPUT')
         OBSMAP_INPUT = string_value
      case ('OBSMAP_OUTPUT')
         OBSMAP_OUTPUT = string_value
      case default
         write(log_io,*)
     $        'STRING_SETPARAM_OBSORT: Unrecognized variable "'//
     $        LL_symbol_name//'"'
         error_code = -1
         return
      end select

      write(log_io,'(1x,a)')
     $     'STRING_SETPARAM_OBSORT: Variable '//
     $     LL_symbol_name//' set to "'//
     $     trim(string_value)//'"'

      END SUBROUTINE string_setparam_obsort


