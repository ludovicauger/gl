SUBROUTINE FORECAST_DAYS_CALC(YDRIP)
!****-------------------------------------------------------------------
!**** *FORECAST_DAYS_CALC* - Print out instantaneous forecast days per day
!****-------------------------------------------------------------------
!     Purpose.   A useful diagnostic of performance when benchmarking
!     --------   

!     Author.
!     -------
!        George Mozdzynski   *ECMWF*

!     Modifications:
!     --------------
!      K. Yessad (July 2014): Move some variables.
!      F. Vana  05-Mar-2015  Support for single precision
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT3   , ONLY : NSTEP
USE YOMRIP   , ONLY : TRIP
USE YOMMP0   , ONLY : MYPROC
USE YOMLUN   , ONLY : NULOUT

!------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(TRIP),INTENT(INOUT):: YDRIP
REAL(KIND=JPRD) :: ZCLOCK,ZCLOCK_DIFF,ZFDPD,ZFDPD_MEAN
INTEGER(KIND=JPIM) :: ISTEP_DIFF
REAL(KIND=JPRD),SAVE :: ZCLOCK_RAD
REAL(KIND=JPRD),SAVE :: ZFDPD_MAX=0.0_JPRD
INTEGER(KIND=JPIM),SAVE :: ISTEP_RAD
REAL(KIND=JPRD),SAVE :: ZFDPD_SUM=0.0_JPRD
INTEGER(KIND=JPIM),SAVE :: IFDPD_COUNT=0
LOGICAL,SAVE :: LLFIRST=.TRUE.
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "user_clock.h"

!------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FORECAST_DAYS_CALC',0,ZHOOK_HANDLE)
ASSOCIATE(TSTEP=>YDRIP%TSTEP)
!------------------------------------------------------------------------------

IF( MYPROC==1 .AND. NSTEP > 1 )THEN
  CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)
  IF( LLFIRST )THEN
    ISTEP_RAD=NSTEP
    ZCLOCK_RAD=ZCLOCK
    LLFIRST=.FALSE.
  ELSE
    ISTEP_DIFF=NSTEP-ISTEP_RAD
    ZCLOCK_DIFF=ZCLOCK-ZCLOCK_RAD
    ZFDPD=REAL(ISTEP_DIFF)*TSTEP/ZCLOCK_DIFF
    ZFDPD_MAX=MAX(ZFDPD_MAX,ZFDPD)
    ZFDPD_SUM=ZFDPD_SUM+ZFDPD
    IFDPD_COUNT=IFDPD_COUNT+1
    ZFDPD_MEAN=ZFDPD_SUM/REAL(IFDPD_COUNT,JPRD)
    WRITE(NULOUT,'(A,I6,3(A,F10.1))')'AT TIMESTEP ',NSTEP,' INSTANTANEOUS FORECAST DAYS PER DAY=',&
     & ZFDPD,' MEAN=',ZFDPD_MEAN,' MAX=',ZFDPD_MAX
    ISTEP_RAD=NSTEP
    ZCLOCK_RAD=ZCLOCK
  ENDIF
ENDIF

!------------------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FORECAST_DAYS_CALC',1,ZHOOK_HANDLE)
END SUBROUTINE FORECAST_DAYS_CALC
