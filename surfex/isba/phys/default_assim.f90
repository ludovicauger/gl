!     #############################
      MODULE MODI_DEFAULT_ASSIM
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE DEFAULT_ASSIM(OASSIM,HASSIM)
!
!
LOGICAL,           INTENT(OUT) :: OASSIM     ! time-step for run
CHARACTER(LEN=5),  INTENT(OUT) :: HASSIM   ! type of photosynthesis
!                                          ! 'PLUS '
!                                          ! '2DVAR'
END SUBROUTINE DEFAULT_ASSIM
!
END INTERFACE

END MODULE MODI_DEFAULT_ASSIM
!
!     ########################################################################
      SUBROUTINE DEFAULT_ASSIM(OASSIM,HASSIM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ########################################################################
!
!!****  *DEFAULT_ISBA* - routine to set default values for the configuration for ISBA assimilation scheme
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
!!	L. Jarlan  *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    02/2005
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
LOGICAL,           INTENT(OUT) :: OASSIM     ! assimilation or not
CHARACTER(LEN=5),  INTENT(OUT) :: HASSIM   ! type of corrections
!                                          ! 'PLUS '
!                                          ! '2DVAR'
!
!-------------------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DEFAULT_ASSIM',0,ZHOOK_HANDLE)
OASSIM = .FALSE.
HASSIM = "PLUS "
!
IF (LHOOK) CALL DR_HOOK('DEFAULT_ASSIM',1,ZHOOK_HANDLE)
END SUBROUTINE DEFAULT_ASSIM
