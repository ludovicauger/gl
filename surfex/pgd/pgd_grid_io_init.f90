!      ######################
MODULE MODI_PGD_GRID_IO_INIT
!      ######################
!
INTERFACE

      SUBROUTINE PGD_GRID_IO_INIT(HPROGRAM)

CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling READ_PGD

END SUBROUTINE PGD_GRID_IO_INIT

END INTERFACE

END MODULE MODI_PGD_GRID_IO_INIT
!
!     ######################################
      SUBROUTINE PGD_GRID_IO_INIT(HPROGRAM)
!     ######################################
!!
!!    PURPOSE
!!    -------
!!
!!
!!    METHOD
!!    ------
!!   
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson                   Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original     13/10/03
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
IMPLICIT NONE
!
!*    0.1    Declaration of dummy arguments
!            ------------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling READ_PGD
!
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
!------------------------------------------------------------------------------
!
IF (HPROGRAM=='MESONH') THEN
  CALL PGD_GRID_IO_INIT_MNH
END IF
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE PGD_GRID_IO_INIT
