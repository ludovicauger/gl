SUBROUTINE ref_time(iodate, iotime, reftime)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMSTDIN , ONLY : MIN_YEAR


IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  :: iodate ! Date in format YYYYMMDD
INTEGER(KIND=JPIM), intent(in)  :: iotime ! Time in format HHMMSS
INTEGER(KIND=JPIM), intent(out) ::&
     &reftime              ! Reference time since NREFYYYYMMDD in minutes


! === END OF INTERFACE BLOCK ===
INTEGER(KIND=JPIM), parameter :: NHOUPDAY =   24
INTEGER(KIND=JPIM), parameter :: NMINPHOU =   60
INTEGER(KIND=JPIM) :: NREFYYYYMMDD
INTEGER(KIND=JPIM), save      :: NREFMINUTES   = -1
INTEGER(KIND=JPIM), save      :: prev_min_year = -1
INTEGER(KIND=JPIM) :: HH, MM, SS, iret
INTEGER(KIND=JPIM) ::  IYMD2CD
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



