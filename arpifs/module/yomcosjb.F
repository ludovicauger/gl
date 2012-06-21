      MODULE YOMCOSJB

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Cost function management of first guess constraint
!*    (for data assimilation)

! FJBCOST  :  VALUE OF THE COST-FUNCTION
! RINCLJB  :  1 IF VALUE TO BE CONSIDERED FOR THE MINIMIZATION
!             0 IF NOT

!     REAL FJBCOST(NF3D+NFD2D+NVATOVV,NUMP)
!     REAL RINCLJB(NF3D+NFD2D+NVATOVV) or
!     REAL RINCLJB(NF3D+NFD2D+NFC2D+NVATOVV) if LOROCTV

      REAL,ALLOCATABLE:: FJBCOST(:,:) 
      REAL,ALLOCATABLE:: RINCLJB(:) 

!     ------------------------------------------------------------------
      END MODULE YOMCOSJB
