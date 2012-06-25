!     #############################
      MODULE MODI_DEFAULT_SSO
!     #############################
INTERFACE
      SUBROUTINE DEFAULT_SSO(HROUGH,PFRACZ0)
!
!
CHARACTER(LEN=4), INTENT(OUT) :: HROUGH
REAL, INTENT(OUT) :: PFRACZ0

END SUBROUTINE DEFAULT_SSO
!
END INTERFACE

END MODULE MODI_DEFAULT_SSO      
!     ########################################################################
      SUBROUTINE DEFAULT_SSO(HROUGH,PFRACZ0)
!     ########################################################################
!
!!****  *DEFAULT_ISBA* - routine to set default values for 
!                        main logical switch for orographic roughness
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
!!	V. Masson  *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    10/2010
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
IMPLICIT NONE
CHARACTER(LEN=4), INTENT(OUT) :: HROUGH
REAL, INTENT(OUT) :: PFRACZ0
!
!*       0.1   Declarations of arguments
!-------------------------------------------------------------------------------
!
! General switch
!
HROUGH = "NONE"
PFRACZ0=2.
!
END SUBROUTINE DEFAULT_SSO
