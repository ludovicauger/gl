!     #############################
      MODULE MODI_DEFAULT_DEEPSOIL
!     #############################
INTERFACE
      SUBROUTINE DEFAULT_DEEPSOIL(ODEEPSOIL,OPHYSDOMC)
!
!
LOGICAL,           INTENT(OUT) :: ODEEPSOIL
LOGICAL,           INTENT(OUT) :: OPHYSDOMC

END SUBROUTINE DEFAULT_DEEPSOIL
!
END INTERFACE

END MODULE MODI_DEFAULT_DEEPSOIL      
!     ########################################################################
      SUBROUTINE DEFAULT_DEEPSOIL(ODEEPSOIL,OPHYSDOMC)
!     ########################################################################
!
!!****  *DEFAULT_ISBA* - routine to set default values for 
!                        main logical switch for deep soil characteristics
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
!!	P. Le Moigne  *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    05/2008
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
IMPLICIT NONE
LOGICAL, INTENT(OUT) :: ODEEPSOIL
LOGICAL, INTENT(OUT) :: OPHYSDOMC
!
!*       0.1   Declarations of arguments
!-------------------------------------------------------------------------------
!
! General switch
!
ODEEPSOIL = .FALSE.
OPHYSDOMC = .FALSE.
!
END SUBROUTINE DEFAULT_DEEPSOIL
