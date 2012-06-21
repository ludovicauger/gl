      MODULE YOMTIM

      IMPLICIT NONE

!     ------------------------------------------------------------------

!*    Time and date of the real world (both official and computer)

! RSTART : CPU time between the start of the job and last call to SUTIME
! RTIMEF : CPU time between the last two calls to SUTIME
! NJSTART: CPU time at start of integration

      REAL RSTART 
      REAL RTIMEF 
      INTEGER NJSTART 
!     ------------------------------------------------------------------
      END MODULE YOMTIM
