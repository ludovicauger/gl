      SUBROUTINE intarr_setparam_obsort(
     $     log_io, symbol_name, 
     $     intarr_value, arrlen,
     $     error_code)
      implicit none
      integer,       intent(in)  :: log_io
      character*(*), intent(in)  :: symbol_name
      integer,       intent(in)  :: arrlen
      integer,       intent(in)  :: intarr_value(arrlen)
      integer,       intent(out) :: error_code
      END SUBROUTINE intarr_setparam_obsort
