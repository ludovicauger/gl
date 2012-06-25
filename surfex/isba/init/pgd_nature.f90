!     #######################
      MODULE MODI_PGD_NATURE
!     #######################
INTERFACE
      SUBROUTINE PGD_NATURE(HPROGRAM,OECOCLIMAP)
!
!
CHARACTER(LEN=6), INTENT(IN)  :: HPROGRAM   ! program calling surf. schemes
LOGICAL,          INTENT(IN)  :: OECOCLIMAP ! T if parameters are computed with ecoclimap
!                                           ! F if all parameters must be specified
!
END SUBROUTINE PGD_NATURE
!
END INTERFACE
END MODULE MODI_PGD_NATURE
!
!     #############################################################
      SUBROUTINE PGD_NATURE(HPROGRAM,OECOCLIMAP)
!     #############################################################
!
!!****  *PGD_NATURE* - routine to choose initialization of vegetation scheme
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
!!      Original    03/2004
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_SURF_ATM_n, ONLY : CNATURE
!
USE MODI_PGD_ISBA
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
!
CHARACTER(LEN=6), INTENT(IN)  :: HPROGRAM   ! program calling surf. schemes
LOGICAL,          INTENT(IN)  :: OECOCLIMAP ! T if parameters are computed with ecoclimap
!                                           ! F if all parameters must be specified
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
!*       2.     Selection of surface scheme
!               ---------------------------
!
IF (CNATURE=='NONE  ') THEN
  RETURN
ELSE IF (CNATURE=='FLUX  ') THEN
  RETURN
ELSE IF (CNATURE=='ISBA  ' .OR. CNATURE=='TSZ0') THEN
  CALL PGD_ISBA(HPROGRAM,OECOCLIMAP)
END IF
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE PGD_NATURE
