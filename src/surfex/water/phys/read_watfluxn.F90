!     ##########################
      MODULE MODI_READ_WATFLUX_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################
INTERFACE
      SUBROUTINE READ_WATFLUX_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! calling program
!
END SUBROUTINE READ_WATFLUX_n
!
END INTERFACE
END MODULE MODI_READ_WATFLUX_n
!
!     #########################################
      SUBROUTINE READ_WATFLUX_n(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #########################################
!
!!****  *READ_WATFLUX_n* - reads WATFLUX variables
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
!!	V. Masson   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2003 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_WATFLUX_n,      ONLY : XTS, XZ0
!
USE MODI_READ_SURF
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! calling program
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
INTEGER           :: ILU          ! 1D physical dimension
!
INTEGER           :: IRESP          ! Error code after redding
!
CHARACTER(LEN=16) :: YRECFM         ! Name of the article to be read
!
!-------------------------------------------------------------------------------
!
!* 1D physical dimension
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_WATFLUX_N',0,ZHOOK_HANDLE)
YRECFM='SIZE_WATER'
CALL GET_TYPE_DIM_n('WATER ',ILU)
!
!*       3.     Prognostic fields:
!               -----------------
!
!* water temperature
!
ALLOCATE(XTS(ILU))
!
YRECFM='TS_WATER'
  CALL READ_SURF(HPROGRAM,YRECFM,XTS(:),IRESP)
!
!-------------------------------------------------------------------------------
!
!*       4.     Semi-prognostic fields:
!               ----------------------
!
!* roughness length
!
ALLOCATE(XZ0(ILU))
YRECFM='Z0WATER'
XZ0(:) = 0.001
  CALL READ_SURF(HPROGRAM,YRECFM,XZ0(:),IRESP)
!
!-------------------------------------------------------------------------------

!
IF (LHOOK) CALL DR_HOOK('READ_WATFLUX_N',1,ZHOOK_HANDLE)
END SUBROUTINE READ_WATFLUX_n
