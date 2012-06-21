SUBROUTINE ref_time(iodate, iotime, reftime)

#include "tsmbkind.h"

USE YOMSTDIN , ONLY : MIN_YEAR


IMPLICIT NONE

INTEGER_M, intent(in)  :: iodate ! Date in format YYYYMMDD
INTEGER_M, intent(in)  :: iotime ! Time in format HHMMSS
INTEGER_M, intent(out) ::&
     &reftime              ! Reference time since NREFYYYYMMDD in minutes


! === END OF INTERFACE BLOCK ===
INTEGER_M, parameter :: NHOUPDAY =   24
INTEGER_M, parameter :: NMINPHOU =   60
INTEGER_M :: NREFYYYYMMDD
INTEGER_M, save      :: NREFMINUTES   = -1
INTEGER_M, save      :: prev_min_year = -1
INTEGER_M :: HH, MM, SS, iret
INTEGER_M ::  IYMD2CD
external IYMD2CD          ! ECLIB-routine

HH = iotime/10000         ! Hours
MM = mod(iotime/100, 100) ! Minutes
SS = mod(iotime,100)      ! Seconds will be truncated away

!     The following is normally done once per execs lifetime
!     (unless "min_year" has changed in between two calls ...)

if (NREFMINUTES == -1.or. prev_min_year /= min_year) then
  NREFYYYYMMDD  = min_year * 10000 + 0101 ! January 1, YYYY
!-- Y2K compliant
  NREFMINUTES   = IYMD2CD(NREFYYYYMMDD, iret)
  prev_min_year = min_year
endif

!-- Y2K compliant
reftime =&
     &(IYMD2CD(iodate,iret)-NREFMINUTES) * NHOUPDAY * NMINPHOU +&
     &HH * NMINPHOU + MM

END SUBROUTINE ref_time



