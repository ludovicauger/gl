!     #################
      MODULE MODD_IDEAL_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################
!
!!****  *MODD_IDEAL_n - declaration of surface parameters for an inland water surface
!!
!!    PURPOSE
!!    -------
!     Declaration of surface parameters
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None 
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!	V. Masson   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       01/2004
!
!*       0.   DECLARATIONS
!             ------------
!
USE MODD_TYPE_DATE_SURF
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
IMPLICIT NONE

TYPE IDEAL_t
!
! Time-step:
!
  REAL                                  :: XTSTEP  ! time step
!
  REAL                                  :: XOUT_TSTEP  ! output writing time step
!
!
!
END TYPE IDEAL_t

TYPE(IDEAL_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: IDEAL_MODEL

REAL, POINTER :: XTSTEP=>NULL()
REAL, POINTER :: XOUT_TSTEP=>NULL()

CONTAINS

SUBROUTINE IDEAL_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
!
! Current model is set to model KTO
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_IDEAL_N:IDEAL_GOTO_MODEL',0,ZHOOK_HANDLE)
XTSTEP=>IDEAL_MODEL(KTO)%XTSTEP
XOUT_TSTEP=>IDEAL_MODEL(KTO)%XOUT_TSTEP

IF (LHOOK) CALL DR_HOOK('MODD_IDEAL_N:IDEAL_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE IDEAL_GOTO_MODEL

END MODULE MODD_IDEAL_n
