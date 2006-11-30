MODULE YOMCOSJC

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Constraint cost function management
!*    (for data assimilation)

! FJCCOST  :  VALUE OF THE COST-FUNCTION
! RINCLJC  :  1. IF VALUE TO BE CONSIDERED FOR THE MINIMIZATION
!             0. IF NOT

!      REAL FJCCOST(NF3D+NFD2D,NUMP)
!      REAL RINCLJC(NF3D+NFD2D)

REAL(KIND=JPRB),ALLOCATABLE:: FJCCOST(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RINCLJC(:)

!     ------------------------------------------------------------------
END MODULE YOMCOSJC
