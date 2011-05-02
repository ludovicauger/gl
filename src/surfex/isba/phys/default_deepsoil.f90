!     #############################
      MODULE MODI_DEFAULT_DEEPSOIL
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DEFAULT_DEEPSOIL',0,ZHOOK_HANDLE)
ODEEPSOIL = .FALSE.
OPHYSDOMC = .FALSE.
!
IF (LHOOK) CALL DR_HOOK('DEFAULT_DEEPSOIL',1,ZHOOK_HANDLE)
END SUBROUTINE DEFAULT_DEEPSOIL
