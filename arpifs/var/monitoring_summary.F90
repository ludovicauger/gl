SUBROUTINE MONITORING_SUMMARY

!**** SUBROUTINE MONITORING_SUMMARY - WRITE-OUT OF OBS. 

!     PURPOSE
!     -------

!        WRITE-OUT OF CMA ARRAY

!**   INTERFACE
!     ---------

!        CALL MONITORING_SUMMARY

!     AUTHOR.
!     -------
!      A. Fouilloux   ECMWF     13/05/2012
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMDB
IMPLICIT NONE

REAL(KIND=JPRB)    :: ZHOOK_HANDLE
REAL(KIND=JPRB)    :: ZINFO(0)
INTEGER(KIND=JPIM) :: IOBS, IRET, INFO(0)

#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"

#include "openmp_obs.h"

!     ------------------------------------------------------------------

!*       1.       INITIAL DEFINITIONS

IF (LHOOK) CALL DR_HOOK('MONITORING_SUMMARY',0,ZHOOK_HANDLE)

WRITE(NULOUT,'('' *** MONITORING SUMMARY '')')
WRITE(NULOUT,*) '|    REPORTYPE    |    VARNO      |   COUNT    |'
CALL GETDB('STAT_OBS', 3, IRET, INFO, 0, ZINFO,0,-1,-1,-1,-1,-1,-1)
IF (IRET > 0) THEN
  DO IOBS=1, IRET
! first column contains count
    WRITE(NULOUT, *) &
     & ROBHDR(IOBS, MDB_REPORTYPE_AT_HDR), &
     & ROBHDR(IOBS,MDBVNM), ROBHDR(IOBS, 1) 
  ENDDO
ENDIF
CALL PUTDB('STAT_OBS', 3, IRET, INFO, 0, ZINFO, 0)
CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MONITORING_SUMMARY',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE MONITORING_SUMMARY
