INTERFACE
     SUBROUTINE CH_AER_INIT(PCHEM,PAERO, PRHODREF)
!!   ############################################################
!!
!!
!!    EXTERNAL
!!    --------
!!    None
!!
USE MODD_CH_AEROSOL
USE MODD_CH_AERO_n
USE MODD_CH_M9,     ONLY : CNAMES
USE MODD_CH_MNHC_n, ONLY : LCH_INIT_FIELD
USE MODD_NSV
!!
IMPLICIT NONE
!!
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
!*      0.1    declarations of arguments
!
REAL,   DIMENSION(:,:,:,:),    INTENT(INOUT)   :: PCHEM, PAERO
REAL,   DIMENSION(:,:,:),      INTENT(IN)      :: PRHODREF
!
END SUBROUTINE CH_AER_INIT
END INTERFACE
