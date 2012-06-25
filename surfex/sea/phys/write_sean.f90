!     #######################
      MODULE MODI_WRITE_SEA_n
!     #######################
INTERFACE
      SUBROUTINE WRITE_SEA_n(HPROGRAM,HWRITE)
!
CHARACTER(LEN=6),    INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=3),    INTENT(IN)  :: HWRITE    ! 'PGD' : only physiographic fields are written
!                                             ! 'ALL' : all fields are written

END SUBROUTINE WRITE_SEA_n
!
END INTERFACE
END MODULE MODI_WRITE_SEA_n
!
!     ####################################
      SUBROUTINE WRITE_SEA_n(HPROGRAM,HWRITE)
!     ####################################
!
!!****  *WRITE_SEA_n* - routine to write surface variables in their respective files
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	V. Masson   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2003
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_SURF_ATM_n, ONLY : CSEA
!
USE MODI_WRITE_SEAFLUX_n
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),    INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=3),    INTENT(IN)  :: HWRITE    ! 'PGD' : only physiographic fields are written
!                                             ! 'ALL' : all fields are written
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
!*       1.     Selection of surface scheme
!               ---------------------------
!
IF (CSEA=='SEAFLX') THEN
  CALL WRITE_SEAFLUX_n(HPROGRAM,HWRITE)
END IF
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE WRITE_SEA_n
