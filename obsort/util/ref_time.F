      SUBROUTINE ref_time(iodate, iotime, reftime)

      USE YOMSTDIN , ONLY : MIN_YEAR

      implicit none
      integer, intent(in)  :: iodate ! Date in format YYYYMMDD
      integer, intent(in)  :: iotime ! Time in format HHMMSS
      integer, intent(out) :: 
     $     reftime              ! Reference time since NREFYYYYMMDD in minutes
! === END OF INTERFACE BLOCK ===


      integer, parameter :: NHOUPDAY =   24
      integer, parameter :: NMINPHOU =   60
      integer NREFYYYYMMDD
      integer, save      :: NREFMINUTES   = -1
      integer, save      :: prev_min_year = -1
      integer HH, MM, SS, iret
      integer  IYMD2CD
      external IYMD2CD          ! ECLIB-routine

      HH = iotime/10000         ! Hours
      MM = mod(iotime/100, 100) ! Minutes
      SS = mod(iotime,100)      ! Seconds will be truncated away

c     The following is normally done once per execs lifetime
c     (unless "min_year" has changed in between two calls ...)

      if (NREFMINUTES == -1 .or. prev_min_year /= min_year) then
         NREFYYYYMMDD  = min_year * 1 00 00 + 0101 ! January 1, YYYY
c-- Y2K compliant
         NREFMINUTES   = IYMD2CD(NREFYYYYMMDD, iret)
         prev_min_year = min_year
      endif

c-- Y2K compliant
      reftime = 
     $     (IYMD2CD(iodate,iret)-NREFMINUTES) * NHOUPDAY * NMINPHOU +
     $     HH * NMINPHOU + MM

      END SUBROUTINE ref_time


