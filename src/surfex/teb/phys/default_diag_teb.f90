!     #############################
      MODULE MODI_DEFAULT_DIAG_TEB
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE DEFAULT_DIAG_TEB(K2M,OSURF_BUDGET,ORAD_BUDGET,OSURF_MISC_BUDGET,&
      OSURF_BUDGETC,PDIAG_TSTEP,ORESET_BUDGETC)
!
!
INTEGER,  INTENT(OUT) :: K2M               ! flag for operational 2m quantities
LOGICAL,  INTENT(OUT) :: OSURF_BUDGET      ! flag for surface budget
LOGICAL,  INTENT(OUT) :: ORAD_BUDGET       ! flag for radiative budget
LOGICAL,  INTENT(OUT) :: OSURF_MISC_BUDGET ! flag for surface miscellaneous budget
LOGICAL,  INTENT(OUT) :: OSURF_BUDGETC     ! flag for cumulated surface budget
LOGICAL,  INTENT(OUT) :: ORESET_BUDGETC     ! flag for cumulated surface budget
REAL,     INTENT(OUT) :: PDIAG_TSTEP       ! time-step for writing
!
END SUBROUTINE DEFAULT_DIAG_TEB
!
END INTERFACE
END MODULE MODI_DEFAULT_DIAG_TEB
!
!     ###########################################################################
      SUBROUTINE DEFAULT_DIAG_TEB(K2M,OSURF_BUDGET,ORAD_BUDGET,OSURF_MISC_BUDGET,&
        OSURF_BUDGETC, PDIAG_TSTEP,ORESET_BUDGETC)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###########################################################################
!
!!****  *DEFAULT_DIAG_TEB* - routine to set default values for the choice of diagnostics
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
!!      Modified    10/2004 by P. Le Moigne: add budget switch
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
INTEGER,  INTENT(OUT) :: K2M                ! flag for operational 2m quantities
LOGICAL,  INTENT(OUT) :: OSURF_BUDGET       ! flag for surface budget
LOGICAL,  INTENT(OUT) :: ORAD_BUDGET        ! flag for radiative budget
LOGICAL,  INTENT(OUT) :: OSURF_MISC_BUDGET  ! flag for surface budget
LOGICAL,  INTENT(OUT) :: OSURF_BUDGETC      ! flag for cumulated surface budget
LOGICAL,  INTENT(OUT) :: ORESET_BUDGETC     ! flag for cumulated surface budget
REAL,     INTENT(OUT) :: PDIAG_TSTEP        ! time-step for writing
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DEFAULT_DIAG_TEB',0,ZHOOK_HANDLE)
K2M = 0
OSURF_BUDGET      = .FALSE.
ORAD_BUDGET       = .FALSE.
OSURF_MISC_BUDGET = .FALSE.
OSURF_BUDGETC     = .FALSE.
ORESET_BUDGETC    = .FALSE.
PDIAG_TSTEP       = XUNDEF
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('DEFAULT_DIAG_TEB',1,ZHOOK_HANDLE)
END SUBROUTINE DEFAULT_DIAG_TEB
