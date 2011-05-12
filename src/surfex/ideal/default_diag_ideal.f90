!     #############################
      MODULE MODI_DEFAULT_DIAG_IDEAL
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE DEFAULT_DIAG_IDEAL(K2M,OSURF_BUDGET,ORAD_BUDGET,PDIAG_TSTEP)
!
!
INTEGER,  INTENT(OUT) :: K2M           ! flag for operational 2m quantities
LOGICAL,  INTENT(OUT) :: OSURF_BUDGET  ! flag for surface budget
LOGICAL,  INTENT(OUT) :: ORAD_BUDGET   ! flag for radiative budget
REAL,     INTENT(OUT) :: PDIAG_TSTEP   ! time-step for writing
!
END SUBROUTINE DEFAULT_DIAG_IDEAL
!
END INTERFACE
END MODULE MODI_DEFAULT_DIAG_IDEAL
!
!     ########################################################################
      SUBROUTINE DEFAULT_DIAG_IDEAL(K2M,OSURF_BUDGET,ORAD_BUDGET,PDIAG_TSTEP)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ########################################################################
!
!!****  *DEFAULT_DIAG_IDEAL* - routine to set default values for the choice of diagnostics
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
!!      Original    01/2004 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
!
INTEGER,  INTENT(OUT) :: K2M           ! flag for operational 2m quantities
LOGICAL,  INTENT(OUT) :: OSURF_BUDGET  ! flag for surface budget
LOGICAL,  INTENT(OUT) :: ORAD_BUDGET   ! flag for radiative budget
REAL,     INTENT(OUT) :: PDIAG_TSTEP   ! time-step for writing
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DEFAULT_DIAG_IDEAL',0,ZHOOK_HANDLE)
print*,'ici 1'
!
K2M = 0
print*,'ici 2'
OSURF_BUDGET = .FALSE.
print*,'ici 3'
ORAD_BUDGET  = .FALSE.
print*,'ici 4'
PDIAG_TSTEP  = XUNDEF
print*,'ici 5'
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('DEFAULT_DIAG_IDEAL',1,ZHOOK_HANDLE)
END SUBROUTINE DEFAULT_DIAG_IDEAL
