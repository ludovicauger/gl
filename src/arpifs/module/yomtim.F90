MODULE YOMTIM

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Time and date of the real world (both official and computer)

! RSTART : CPU time between the start of the job and last call to the timer
! RVSTART : vector CPU time between the start of the job and last call to the
! RTIMEF : wallclock time between the last two calls to the timer

REAL(KIND=JPRB) :: RSTART
REAL(KIND=JPRB) :: RVSTART
REAL(KIND=JPRB) :: RTIMEF

!     ------------------------------------------------------------------
END MODULE YOMTIM
