SUBROUTINE FINOEREV(PERERR,POBSERR,PMDI,PFINOERR)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(IN)    :: PERERR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POBSERR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMDI 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFINOERR 
REAL(KIND=JPRB) :: ZOERRSQ, ZPERRSQ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!****  SUBROUTINE FINOEREV - EVALUATE FINAL PRE-PROCESSING OBS. ERROR

!         D. VASILJEVIC     ECMWF    21/10/94

!      PURPOSE
!      -------

!        FINAL PRE-PROCESSING OBS. ERROR

!**   INTERFACE
!     ---------

!        CALL FINOEREV(PERERR,POBSERR,PMDI,PFINOERR)
!     WHERE:
!           PERERR   = PERSISTENCE ERROR
!           PMDI     = MISSING IND.
!           POBSERR  = OBS. ERROR
!           PMDI     = MISSING IND.
!           PFINOERR = FINAL OBS. ERROR

!         FINOEREV IS CALLED BY SUBROUTINES

!     METHOD
!     ------

!        THE FINAL PRE-PROCESSING OBS. ERROR IS CREATED AS SQRT OF
!     PERSISTENCE AND OBSERVATION ERROR.

!     EXTERNALS
!     ---------

!        NONE

!**   HISTORY
!     -------

!-----------------------------------------------------------------------

!*

!        0.       PRESET
!                 ------

IF (LHOOK) CALL DR_HOOK('FINOEREV',0,ZHOOK_HANDLE)
PFINOERR = PMDI
ZPERRSQ  = PMDI
ZOERRSQ  = PMDI
!*
!-----------------------------------------------------------------------

!        1.       FINAL PRE-PROCESSING OBS. ERROR
!                 -------------------------------

!*          1.0   BOTH ERRORS MISSING

IF(PERERR  == PMDI.AND.POBSERR == PMDI     )                     GO TO 2

!*          1.1   SQUARE PERSISTENCE ERROR

IF(PERERR  == PMDI)                          GO TO 120
ZPERRSQ  = PERERR**2

!*          1.2   SQUARE OBSERVATION ERROR

120 CONTINUE
IF(POBSERR == PMDI)                          GO TO 130
ZOERRSQ  = POBSERR**2

!*          1.3   FINAL OBSERVATION ERROR

130 CONTINUE
IF(ZPERRSQ == PMDI)       THEN
  PFINOERR = POBSERR
ELSEIF(ZOERRSQ == PMDI)  THEN
  PFINOERR = PERERR
ELSE
  PFINOERR = SQRT(ZPERRSQ+ZOERRSQ)
ENDIF
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

2 CONTINUE
IF (LHOOK) CALL DR_HOOK('FINOEREV',1,ZHOOK_HANDLE)
END SUBROUTINE FINOEREV

