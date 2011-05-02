!     ############################
      MODULE MODI_ALLOCATE_GR_SNOW
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ############################
!
INTERFACE
!
      SUBROUTINE ALLOCATE_GR_SNOW(TPSNOW,KLU,KPATCH)
!
USE MODD_TYPE_SNOW
!
TYPE(SURF_SNOW)                            :: TPSNOW
INTEGER, INTENT(IN)                        :: KLU
INTEGER, INTENT(IN)                        :: KPATCH
!
END SUBROUTINE ALLOCATE_GR_SNOW
!
END INTERFACE
!
END MODULE MODI_ALLOCATE_GR_SNOW
!
!     ##############################################
      SUBROUTINE ALLOCATE_GR_SNOW(TPSNOW,KLU,KPATCH)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##############################################
!
!!****  *ALLOCATE_GR_SNOW* - 
!!
!!    PURPOSE
!!    -------
!!
!!
!!**  METHOD
!!    ------
!!
!!       TPSNOW%SCHEME must yet be initialized
!!    
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!      Book 2
!!
!!    AUTHOR
!!    ------
!!	
!!      V.Masson  Meteo-France
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    20/01/99
!
!!     F.Solmon     06/00 Adapt for patch cases 
!!     V. Masson    01/2004 Externalization
!!     A. Bogatchev 09/2005 EBA snow option
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_TYPE_SNOW
USE MODD_SURF_PAR,    ONLY : XUNDEF
!
IMPLICIT NONE
!
!*       0.1   Declaration of arguments
!              ------------------------
!
TYPE(SURF_SNOW)                            :: TPSNOW
INTEGER, INTENT(IN)                        :: KLU
INTEGER, INTENT(IN)                        :: KPATCH
!
!*       0.2   Declaration of local variables
!              ------------------------------
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ALLOCATE_GR_SNOW',0,ZHOOK_HANDLE)
IF (TPSNOW%SCHEME=='NON'                           ) TPSNOW%NLAYER=0
IF (TPSNOW%SCHEME=='D95' .OR. TPSNOW%SCHEME=='1-L' .OR. TPSNOW%SCHEME=='EBA') TPSNOW%NLAYER=1
IF (TPSNOW%SCHEME=='3-L'                           ) TPSNOW%NLAYER=3
!

IF (TPSNOW%SCHEME=='D95' .OR. TPSNOW%SCHEME=='1-L' .OR. TPSNOW%SCHEME=='3-L' .OR. TPSNOW%SCHEME=='EBA') THEN
  ALLOCATE(TPSNOW%WSNOW(KLU,TPSNOW%NLAYER,KPATCH))
  TPSNOW%WSNOW = 0.
ELSE
  ALLOCATE(TPSNOW%WSNOW(0,0,0))
END IF
!

IF (TPSNOW%SCHEME=='1-L' ) THEN
  ALLOCATE(TPSNOW%T(KLU,TPSNOW%NLAYER,KPATCH))
  TPSNOW%T = XUNDEF
ELSE
  ALLOCATE(TPSNOW%T(0,0,0))
END IF
!

IF (TPSNOW%SCHEME=='D95' .OR. TPSNOW%SCHEME=='1-L' .OR. TPSNOW%SCHEME=='3-L' .OR. TPSNOW%SCHEME=='EBA') THEN
  ALLOCATE(TPSNOW%RHO(KLU,TPSNOW%NLAYER,KPATCH))
  TPSNOW%RHO = XUNDEF
ELSE
  ALLOCATE(TPSNOW%RHO(0,0,0))
END IF
!

IF (TPSNOW%SCHEME=='3-L' ) THEN
  ALLOCATE(TPSNOW%HEAT(KLU,TPSNOW%NLAYER,KPATCH))
  TPSNOW%HEAT = XUNDEF
ELSE
  ALLOCATE(TPSNOW%HEAT(0,0,0))
END IF
!
IF (TPSNOW%SCHEME=='D95' .OR. TPSNOW%SCHEME=='1-L' .OR. TPSNOW%SCHEME=='3-L' .OR. TPSNOW%SCHEME=='EBA') THEN
  ALLOCATE(TPSNOW%ALB(KLU,KPATCH))
  TPSNOW%ALB = XUNDEF
ELSE
  ALLOCATE(TPSNOW%ALB(0,0))
END IF
!

IF (TPSNOW%SCHEME=='1-L'  .OR. TPSNOW%SCHEME=='3-L') THEN
  ALLOCATE(TPSNOW%EMIS(KLU,KPATCH))
  TPSNOW%EMIS = XUNDEF
ELSE
  ALLOCATE(TPSNOW%EMIS(0,0))
END IF
!
IF (TPSNOW%SCHEME=='1-L'  .OR. TPSNOW%SCHEME=='3-L') THEN
  ALLOCATE(TPSNOW%TS(KLU,KPATCH))
  TPSNOW%TS = XUNDEF
ELSE
  ALLOCATE(TPSNOW%TS(0,0))
END IF
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('ALLOCATE_GR_SNOW',1,ZHOOK_HANDLE)
END SUBROUTINE ALLOCATE_GR_SNOW
