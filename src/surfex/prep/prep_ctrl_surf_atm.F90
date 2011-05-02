!     #############################
      MODULE MODI_PREP_CTRL_SURF_ATM
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE PREP_CTRL_SURF_ATM(K2M,OSURF_BUDGET,O2M_MIN_ZS,ORAD_BUDGET, &
                                       OCOEF,OSURF_VARS,ONOWRITE_TEXFILE,KLUOUT)
!
!
INTEGER,  INTENT(INOUT) :: K2M           ! flag for operational 2m quantities
LOGICAL,  INTENT(INOUT) :: OSURF_BUDGET  ! flag for surface budget
LOGICAL,  INTENT(INOUT) :: O2M_MIN_ZS    ! flag for 2m quantities on min.  orography
LOGICAL,  INTENT(INOUT) :: ORAD_BUDGET   ! flag for radiative budget
LOGICAL,  INTENT(INOUT) :: OCOEF         ! flag for transfer coefficient
LOGICAL,  INTENT(INOUT) :: OSURF_VARS    ! flag for surface variables
LOGICAL,  INTENT(INOUT) :: ONOWRITE_TEXFILE    ! flag for surface variables
INTEGER,  INTENT(IN)    :: KLUOUT        ! unit number
!
END SUBROUTINE PREP_CTRL_SURF_ATM
!
END INTERFACE
END MODULE MODI_PREP_CTRL_SURF_ATM
!
!     ########################################################################
      SUBROUTINE PREP_CTRL_SURF_ATM(K2M,OSURF_BUDGET,O2M_MIN_ZS,ORAD_BUDGET, &
                                       OCOEF,OSURF_VARS,ONOWRITE_TEXFILE,KLUOUT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ########################################################################
!
!!****  *PREP_CTRL_SURF_ATM* - routine to check that diagnostics are switched off
!!                             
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
!!	P. Le Moigne   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    04/2007 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
USE MODI_TEST_NAM_VAR_SURF
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
!
INTEGER,  INTENT(INOUT) :: K2M           ! flag for operational 2m quantities
LOGICAL,  INTENT(INOUT) :: OSURF_BUDGET  ! flag for surface budget
LOGICAL,  INTENT(INOUT) :: O2M_MIN_ZS    ! flag for 2m quantities on min.  orography
LOGICAL,  INTENT(INOUT) :: ORAD_BUDGET   ! flag for radiative budget
LOGICAL,  INTENT(INOUT) :: OCOEF         ! flag for transfer coefficients
LOGICAL,  INTENT(INOUT) :: OSURF_VARS    ! flag for surface variables
LOGICAL,  INTENT(INOUT) :: ONOWRITE_TEXFILE    ! flag for surface variables
INTEGER,  INTENT(IN)    :: KLUOUT        ! unit number
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PREP_CTRL_SURF_ATM',0,ZHOOK_HANDLE)
K2M = 0
!
OSURF_BUDGET  = .FALSE.
O2M_MIN_ZS    = .FALSE.
ORAD_BUDGET   = .FALSE.
OCOEF         = .FALSE.
OSURF_VARS    = .FALSE.
!
ONOWRITE_TEXFILE  = .TRUE.
!
WRITE(KLUOUT,*)'SURF_ATM DIAGNOSTICS DESACTIVATED'
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PREP_CTRL_SURF_ATM',1,ZHOOK_HANDLE)
END SUBROUTINE PREP_CTRL_SURF_ATM
