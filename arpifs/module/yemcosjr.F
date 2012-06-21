      MODULE YEMCOSJR



      IMPLICIT NONE

!     ------------------------------------------------------------------

!*    Cost function management for a reference (for data assimilation)

! FUVB(1,.,.)  :  VALUE OF THE COST-FUNCTION
! FUVB(2,.,.)  :  1 IF VALUE TO BE CONSIDERED FOR THE MINIMIZATION
!                 0 IF NOT

      REAL,ALLOCATABLE:: FUVB(:,:,:)


!     ------------------------------------------------------------------
      END MODULE YEMCOSJR
