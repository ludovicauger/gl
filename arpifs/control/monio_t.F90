SUBROUTINE MONIO_T(YDRIP,K___TS,KN1___,KNFR___,KN___TS,KN___TSMIN,KSTART,LDCOND)

!   Purpose:
!   --------
!    ??????

!   Author:
!   -------
!    ??????

!   Modifications:
!   --------------
!      K. Yessad (July 2014): Move some variables.
!--------------------------------------------------------------------------------

USE PARKIND1, ONLY : JPRB, JPIM
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE YOMRIP  , ONLY : TRIP

!--------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(TRIP)         , INTENT (IN)           :: YDRIP
INTEGER (KIND=JPIM), INTENT (INOUT)        :: K___TS (0:)      !  KPOSTS
INTEGER (KIND=JPIM), INTENT (IN)           :: KN1___           !  N1POS
INTEGER (KIND=JPIM), INTENT (IN)           :: KNFR___          !  NFRPOS
INTEGER (KIND=JPIM), INTENT (IN)           :: KN___TS (0:)     !  NPOSTS
INTEGER (KIND=JPIM), INTENT (IN), OPTIONAL :: KN___TSMIN (0:)  !  NPOSTSMIN
INTEGER (KIND=JPIM), INTENT (IN), OPTIONAL :: KSTART
LOGICAL,             INTENT (IN), OPTIONAL :: LDCOND

!--------------------------------------------------------------------------------

REAL (KIND=JPRB), PARAMETER :: ZUNIT = 3600._JPRB

INTEGER (KIND=JPIM) :: JS, ISS
INTEGER (KIND=JPIM) :: ILS
INTEGER (KIND=JPIM) :: ISTART
REAL (KIND=JPRB) :: ZISS, ZISSX, ZMIN
REAL (KIND=JPRB) :: ZTSTEP, ZLS
LOGICAL          :: LLCOND

REAL (KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MONIO_T',0,ZHOOK_HANDLE)
ASSOCIATE(NSTART=>YDRIP%NSTART, NSTOP=>YDRIP%NSTOP, TSTEP=>YDRIP%TSTEP)
!--------------------------------------------------------------------------------

ISTART = NSTART
IF (PRESENT (KSTART)) ISTART = KSTART

LLCOND = .TRUE.
IF (PRESENT (LDCOND)) LLCOND = LDCOND

ZTSTEP = ABS (TSTEP)
IF(ZTSTEP < TINY (ZLS))THEN
  ZTSTEP = TINY (ZLS)
ENDIF
ZISSX = REAL (HUGE (ILS), JPRB)

IF(KN___TS(0) >= 1)THEN
  DO JS=1,KN___TS(0)
    ISS=KN___TS(JS)*KNFR___
    IF(ISS >= ISTART.AND.ISS <= NSTOP)THEN
      K___TS(KN___TS(JS))=KN1___
    ENDIF
  ENDDO                  
ELSEIF(KN___TS(0) <= -1)THEN
  DO JS=1,-KN___TS(0)
    IF (PRESENT (KN___TSMIN)) THEN
      ZMIN=REAL (KN___TSMIN(JS), JPRB)
    ELSE
      ZMIN=0._JPRB
    ENDIF
    ZISS=ZUNIT*REAL((-KN___TS(JS)+ZMIN/60._JPRB),JPRB)*REAL(KNFR___,JPRB)/ZTSTEP
    ZISS=MIN(ZISSX,ZISS)
    ISS=NINT(ZISS)
    IF(ISS >= ISTART.AND.ISS <= NSTOP)THEN
      K___TS(ISS/MAX(1,KNFR___))=KN1___
    ENDIF
  ENDDO
ELSEIF (LLCOND) THEN
  DO JS=ISTART,NSTOP
    IF(MOD(JS,MAX(KNFR___,1)) == 0)THEN
      K___TS(JS/MAX(1,KNFR___))=KN1___
    ENDIF
  ENDDO
ENDIF

!--------------------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('MONIO_T',1,ZHOOK_HANDLE)
END SUBROUTINE MONIO_T

