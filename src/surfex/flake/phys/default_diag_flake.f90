!     #############################
      MODULE MODI_DEFAULT_DIAG_FLAKE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE DEFAULT_DIAG_FLAKE(K2M,OSURF_BUDGET,ORAD_BUDGET,PDIAG_TSTEP &
                                    ,OWATER_PROFILE, PZWAT_PROFILE)
!
!
INTEGER,  INTENT(OUT) :: K2M           ! flag for operational 2m quantities
LOGICAL,  INTENT(OUT) :: OSURF_BUDGET  ! flag for surface budget
LOGICAL,  INTENT(OUT) :: ORAD_BUDGET   ! flag for radiative budget
REAL,     INTENT(OUT) :: PDIAG_TSTEP   ! time-step for writing
LOGICAL,  INTENT(OUT) :: OWATER_PROFILE ! flag for inline computation of water 
                                        !temperature at given depths according
                                        !to FLake model
REAL, DIMENSION(:),POINTER :: PZWAT_PROFILE ! depths where to compute water
                                                ! temperatures according FLake
                                                ! model - variable readed in the
                                                ! namelist
!
END SUBROUTINE DEFAULT_DIAG_FLAKE
!
END INTERFACE
END MODULE MODI_DEFAULT_DIAG_FLAKE
!
!     ########################################################################
      SUBROUTINE DEFAULT_DIAG_FLAKE(K2M,OSURF_BUDGET,ORAD_BUDGET,PDIAG_TSTEP &
                                    ,OWATER_PROFILE, PZWAT_PROFILE)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ########################################################################
!
!!****  *DEFAULT_DIAG_FLAKE* - routine to set default values for the choice of diagnostics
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

LOGICAL,  INTENT(OUT) :: OWATER_PROFILE ! flag for inline computation of water 
                                        !temperature at given depths according
                                        !to FLake model
REAL, DIMENSION(:),POINTER :: PZWAT_PROFILE ! depths where to compute water
                                                ! temperatures according FLake
                                                ! model - variable readed in the
                                                ! namelist
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DEFAULT_DIAG_FLAKE',0,ZHOOK_HANDLE)
K2M = 0
OSURF_BUDGET = .FALSE.
ORAD_BUDGET  = .FALSE.
PDIAG_TSTEP  = XUNDEF

OWATER_PROFILE = .FALSE.
ALLOCATE (PZWAT_PROFILE(100)) !maximum of 100 levels may be asked
PZWAT_PROFILE = XUNDEF

!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('DEFAULT_DIAG_FLAKE',1,ZHOOK_HANDLE)
END SUBROUTINE DEFAULT_DIAG_FLAKE
