      SUBROUTINE get_freeunit(klog_io, kfreeunit)

      implicit none

      integer, intent(in)    :: klog_io
      integer, intent(out)   :: kfreeunit
! === END OF INTERFACE BLOCK ===

      integer, parameter :: jp_MIN_UNIT_NUMBER = 10
      integer, parameter :: jp_MAX_UNIT_NUMBER = 99
      integer j
      logical LL_opened

      do j=jp_MIN_UNIT_NUMBER, jp_MAX_UNIT_NUMBER
         INQUIRE(unit=j, opened=LL_opened)
         if (.not. LL_opened) then
           kfreeunit = j
           write(klog_io,*)
     $          'GET_FREEUNIT: Returning free Fortran-unit#',
     $          kfreeunit
           return
         endif
      enddo

      write(klog_io,*)
     $     'GET_FREEUNIT: Unable to find free Fortran-unit'
      write(klog_io,*)
     $     '              Search range was between ',
     $     jp_MIN_UNIT_NUMBER,' and ',jp_MAX_UNIT_NUMBER
      write(klog_io,*)
     $     '              Try to close some files first.'

      kfreeunit = -1

      END SUBROUTINE get_freeunit




