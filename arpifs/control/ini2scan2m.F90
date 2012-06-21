SUBROUTINE INI2SCAN2M(KVDAUX1,KFLDSGT1AUX)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NUNDEFLD  ,NFLEVG
USE YOMAUX   , ONLY : LVDAUX

!-------------------------------------------------------------------

IMPLICIT NONE

! * DUMMY:
INTEGER(KIND=JPIM),INTENT(OUT)   :: KVDAUX1 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KFLDSGT1AUX 
!-------------------------------------------------------------------

INTEGER(KIND=JPIM) ::  IPTX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------

! Initialise pointers to sensible values to avoid array bounds violations

IF (LHOOK) CALL DR_HOOK('INI2SCAN2M',0,ZHOOK_HANDLE)
KVDAUX1=NUNDEFLD

IPTX=1

IF (LVDAUX) THEN
  KVDAUX1= IPTX
  IPTX = IPTX+NFLEVG
ENDIF

KFLDSGT1AUX=IPTX-1
IF (LHOOK) CALL DR_HOOK('INI2SCAN2M',1,ZHOOK_HANDLE)

END SUBROUTINE INI2SCAN2M
