!      ######################
MODULE MODI_DEFAULT_GRID
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!      ######################
!
INTERFACE

      SUBROUTINE DEFAULT_GRID(HPROGRAM,HGRID)

CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling READ_PGD
CHARACTER(LEN=10), INTENT(OUT) :: HGRID    ! type of grid

END SUBROUTINE DEFAULT_GRID

END INTERFACE

END MODULE MODI_DEFAULT_GRID
!
!     ######################################
      SUBROUTINE DEFAULT_GRID(HPROGRAM,HGRID)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ######################################
!!
!!    PURPOSE
!!    -------
!!   set default for the surface GRID.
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
CHARACTER(LEN=10), INTENT(OUT) :: HGRID    ! type of grid
!
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
!------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DEFAULT_GRID',0,ZHOOK_HANDLE)
IF (HPROGRAM=='MESONH') THEN
  CALL DEFAULT_GRID_MNH(HGRID)
ELSE
  HGRID = 'NONE      '
END IF
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('DEFAULT_GRID',1,ZHOOK_HANDLE)
END SUBROUTINE DEFAULT_GRID
