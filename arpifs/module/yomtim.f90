      MODULE YOMTIM

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Time and date of the real world (both official and computer)

! RSTART : CPU time between the start of the job and last call to the timer
! RVSTART : vector CPU time between the start of the job and last call to the
! RTIMEF : CPU time between the last two calls to the timer
! NJSTART: CPU time at start of integration

      REAL RSTART 
      REAL RVSTART 
      REAL RTIMEF 
      INTEGER NJSTART 
!     ------------------------------------------------------------------
      END MODULE YOMTIM
