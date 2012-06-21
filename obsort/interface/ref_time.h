      SUBROUTINE ref_time(iodate, iotime, reftime)
      implicit none
      integer, intent(in)  :: iodate ! Date in format YYYYMMDD
      integer, intent(in)  :: iotime ! Time in format HHMMSS
      integer, intent(out) :: 
     $     reftime              ! Reference time since NREFYYYYMMDD in minutes
      END SUBROUTINE ref_time
