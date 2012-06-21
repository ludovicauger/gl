SUBROUTINE FINOERR(PERERR,POBSERR,PFINOERR)

!****  SUBROUTINE FINOERR - FORM FINAL PRE-PROCESSING OBS. ERROR

!         D. VASILJEVIC     ECMWF    21/10/94

!      PURPOSE
!      -------

!        FINAL PRE-PROCESSING OBS. ERROR

!**   INTERFACE
!     ---------

!        CALL FINOERR(PERERR,POBSERR,PFINOERR)
!     WHERE:
!           PERERR   = PERSISTENCE ERROR
!           POBSERR  = OBS. ERROR
!           PFINOERR = FINAL OBS. ERROR

!         FINOERR IS CALLED BY SUBROUTINES

!     METHOD
!     ------

!        THE FINAL PRE-PROCESSING OBS. ERROR IS CREATED AS SQRT OF
!     PERSISTENCE AND OBSERVATION ERROR.

!     EXTERNALS
!     ---------

!        FINOEREV - FINAL OBS. ERROR EVALUATION (IFS COMMON ROUTINE)

!**   HISTORY
!     -------

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMNUMC  , ONLY : RMDI
USE YOMERR   , ONLY : LFINERCO

IMPLICIT NONE


!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PERERR
REAL(KIND=JPRB) :: PFINOERR
REAL(KIND=JPRB) :: POBSERR


!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: ZOERRSQ, ZPERRSQ


!*

!        0.       PRESET
!                 ------


!*          0.1   PRESET TO MIISING IND.

IF(LFINERCO)      THEN
  CALL FINOEREV(PERERR,POBSERR,RMDI,PFINOERR)
  GO TO 2
ENDIF

!*          0.1   PRESET TO MIISING IND.

PFINOERR = RMDI
ZPERRSQ  = RMDI
ZOERRSQ  = RMDI
!*
!-----------------------------------------------------------------------


!        1.       FINAL PRE-PROCESSING OBS. ERROR
!                 -------------------------------


!*          1.0   BOTH ERRORS MISSING

IF(PERERR  == RMDI.AND.POBSERR == RMDI     )                     GO TO 2

!*          1.1   SQUARE PERSISTENCE ERROR

IF(PERERR  == RMDI)                          GO TO 120
ZPERRSQ  = PERERR**2

!*          1.2   SQUARE OBSERVATION ERROR

120 CONTINUE
IF(POBSERR == RMDI)                          GO TO 130
ZOERRSQ  = POBSERR**2

!*          1.3   FINAL OBSERVATION ERROR

130 CONTINUE
IF(ZPERRSQ == RMDI)       THEN
  PFINOERR = POBSERR
ELSEIF(ZOERRSQ == RMDI)  THEN
  PFINOERR = PERERR
ELSE
  PFINOERR = SQRT(ZPERRSQ+ZOERRSQ)
ENDIF
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

2 CONTINUE
RETURN
END SUBROUTINE FINOERR
