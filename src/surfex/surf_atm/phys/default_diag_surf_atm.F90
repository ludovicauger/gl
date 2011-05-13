!     #############################
      MODULE MODI_DEFAULT_DIAG_SURF_ATM
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE DEFAULT_DIAG_SURF_ATM(K2M,O2M_MIN_ZS,OSURF_BUDGET,ORAD_BUDGET, &
                                       OCOEF,OSURF_VARS,OFRAC,PDIAG_TSTEP,      &
                                       ODIAG_GRID)
!
!
INTEGER,  INTENT(OUT) :: K2M           ! flag for operational 2m quantities
LOGICAL,  INTENT(OUT) :: O2M_MIN_ZS    ! flag for 2m quantities on min.  orography
LOGICAL,  INTENT(OUT) :: OSURF_BUDGET  ! flag for surface budget
LOGICAL,  INTENT(OUT) :: ORAD_BUDGET   ! flag for radiative budget
LOGICAL,  INTENT(OUT) :: OCOEF         ! flag for transfer coefficient
LOGICAL,  INTENT(OUT) :: OSURF_VARS    ! flag for surface variables
LOGICAL,  INTENT(OUT) :: OFRAC         ! flag for fractions of tiles
LOGICAL,  INTENT(OUT) :: ODIAG_GRID    ! flag for mean grid diag
REAL,     INTENT(OUT) :: PDIAG_TSTEP   ! time-step for writing
!
END SUBROUTINE DEFAULT_DIAG_SURF_ATM
!
END INTERFACE
END MODULE MODI_DEFAULT_DIAG_SURF_ATM
!
!     ########################################################################
      SUBROUTINE DEFAULT_DIAG_SURF_ATM(K2M,O2M_MIN_ZS,OSURF_BUDGET,ORAD_BUDGET, &
                                       OCOEF,OSURF_VARS,OFRAC,PDIAG_TSTEP,      &
                                       ODIAG_GRID)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ########################################################################
!
!!****  *DEFAULT_DIAG_SURF_ATM* - routine to set default values for the choice of diagnostics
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
!!      Modified    01/2006 : sea flux parameterization.
!!      B. Decharme   2008    flag for mean grid diag
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
!
INTEGER,  INTENT(OUT) :: K2M           ! flag for operational 2m quantities
LOGICAL,  INTENT(OUT) :: O2M_MIN_ZS    ! flag for 2m quantities on min.  orography
LOGICAL,  INTENT(OUT) :: OSURF_BUDGET  ! flag for surface budget
LOGICAL,  INTENT(OUT) :: ORAD_BUDGET   ! flag for radiative budget
LOGICAL,  INTENT(OUT) :: OCOEF         ! flag for transfer coefficients
LOGICAL,  INTENT(OUT) :: OSURF_VARS    ! flag for surface variables
LOGICAL,  INTENT(OUT) :: OFRAC         ! flag for fractions of tiles
LOGICAL,  INTENT(OUT) :: ODIAG_GRID    ! flag for mean grid diag
REAL,     INTENT(OUT) :: PDIAG_TSTEP   ! time-step for writing
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DEFAULT_DIAG_SURF_ATM',0,ZHOOK_HANDLE)
K2M          = 0
O2M_MIN_ZS   = .FALSE.
!
OSURF_BUDGET = .FALSE.
ORAD_BUDGET  = .FALSE.
OCOEF        = .FALSE.
OSURF_VARS   = .FALSE.
OFRAC        = .FALSE.
!
ODIAG_GRID   = .TRUE.
!
PDIAG_TSTEP  = XUNDEF
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('DEFAULT_DIAG_SURF_ATM',1,ZHOOK_HANDLE)
END SUBROUTINE DEFAULT_DIAG_SURF_ATM
