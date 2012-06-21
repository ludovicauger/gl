      SUBROUTINE intarr_setparam_obsort(
     $     log_io, symbol_name, 
     $     intarr_value, arrlen,
     $     error_code)

      USE YOMSTDIN , ONLY : NUM_TIME_SLOTS
      USE YOMPER   , ONLY : TIME_SLOT_YYYYMMDD,TIME_SLOT_HHMMSS
      USE strhandler, only : toupper

      implicit none

      integer,       intent(in)  :: log_io
      character(len=*), intent(in)  :: symbol_name
      integer,       intent(in)  :: arrlen
      integer,       intent(in)  :: intarr_value(arrlen)
      integer,       intent(out) :: error_code
! === END OF INTERFACE BLOCK ===
      character(len=len(symbol_name)) LL_symbol_name
      integer i(arrlen), j

      error_code = 0
      i(:) = intarr_value(:)

      LL_symbol_name = symbol_name
      call TOUPPER(LL_symbol_name)

      select case (LL_symbol_name)
      case ('TIME_SLOT_YYYYMMDD')
         if (arrlen == NUM_TIME_SLOTS) then
            TIME_SLOT_YYYYMMDD(1:arrlen) = i(1:arrlen)
         else
            write(log_io,*)
     $           'INTARR_SETPARAM_OBSORT: Vector variable "'//
     $           LL_symbol_name//'" has incorrect length.'
             write(log_io,*)
     $           '                        Supplied length = ',arrlen,
     $           '; expected value NUM_TIME_SLOTS = ',NUM_TIME_SLOTS
            error_code = -2
            return
         endif
      case ('TIME_SLOT_HHMMSS')
         if (arrlen == NUM_TIME_SLOTS) then
            TIME_SLOT_HHMMSS(1:arrlen) = i(1:arrlen)
         else
            write(log_io,*)
     $           'INTARR_SETPARAM_OBSORT: Vector variable "'//
     $           LL_symbol_name//'" has incorrect length.'
             write(log_io,*)
     $           '                        Supplied length = ',arrlen,
     $           '; expected value NUM_TIME_SLOTS = ',NUM_TIME_SLOTS
            error_code = -2
            return
         endif
      case default
         write(log_io,*)
     $        'INTARR_SETPARAM_OBSORT: Unrecognized vector variable "'//
     $        LL_symbol_name//'"'
         error_code = -1
         return
      end select

      write(log_io,'(1x,a,i3,a,:,/,(10x,a,i3,a,i12))')
     $     'INTARR_SETPARAM_OBSORT: Vector variable '//
     $     LL_symbol_name//'(1:',arrlen,') has the following values: ',
     $     (LL_symbol_name//'(',j,') = ',i(j),j=1,arrlen)

      END SUBROUTINE intarr_setparam_obsort


