SUBROUTINE RAINGG_PUT_TL(YDGEM, PRAINGG_RR_BUF_TL, KRAINGG_BUF)

!*****RAINGG_PUT_TL* - 4D-VAR RAIN GAUGE ASSIMILATION

!     P. Lopez   ECMWF   August 2012

!     PURPOSE.
!     -------
!     PUT RAIN GAUGE TL FROM GRID-POINT SPACE TO ODB

!**   INTERFACE.
!**   ---------
!**   *CALL* * RAINGG_PUT_TL()*  (FROM GP_MODEL_TL)

!     Explicit arguments :
!     --------------------

!     Modifications :
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!     ------------------------------------------------------------------

USE YOMGEM    , ONLY : TGEM
USE PARKIND1  , ONLY : JPIM     ,JPRB
USE YOMHOOK   , ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE YOMVNMB   , ONLY : NVNUMB
USE YOMECTAB  , ONLY : NTSLVSTST
USE YOMRAINGG , ONLY : RAINGG_OK, RAINGG_PASSIVE, NACCLX, KACCL, KREPTYP
USE YOMLUN    , ONLY : NULOUT
USE YOMCT3    , ONLY : NSTEP
USE YOMDIMO   , ONLY : NACTIM
USE VARNO_MODULE, ONLY : VARNO
USE YOMVAR    , ONLY : NSIM4D

IMPLICIT NONE

TYPE(TGEM) , INTENT(INOUT) :: YDGEM
REAL(KIND=JPRB)   ,INTENT(IN) :: PRAINGG_RR_BUF_TL (YDGEM%NGPTOT,NACCLX)
INTEGER(KIND=JPIM),INTENT(IN) :: KRAINGG_BUF       (YDGEM%NGPTOT,NACCLX)

INTEGER(KIND=JPIM) :: JOBS

INTEGER(KIND=JPIM) :: IRET, IVNM, ITS, IITS, ILEN, JBODY, IBODY, JROF
INTEGER(KIND=JPIM) :: INFO(2)
INTEGER(KIND=JPIM) :: ICMBDY, IACCL
REAL(KIND=JPRB) :: ZINFO(0), ZOBSERR, ZREPERR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "getdb.h"
#include "putdb.h"

#include "fcobs.func.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('RAINGG_PUT_TL',0,ZHOOK_HANDLE)
ASSOCIATE(NGPTOT=>YDGEM%NGPTOT)

! Determine obs time slot for current time step
ITS=-1
DO IITS=1,NACTIM
  IF (NTSLVSTST(IITS) == (NSTEP+1)) THEN
    ITS=IITS
    EXIT
  ENDIF
ENDDO

IF (ITS /= -1) THEN

  ! Loop over possible accumulation lengths
  DO IACCL=1,NACCLX

    INFO(1)=ITS
    INFO(2)=KREPTYP(IACCL)

    CALL GETDB('RAINGG_PUT_RR',0, ILEN, INFO, 2, ZINFO, 0, &
             & -1, ITS, -1, -1, -1, -1)

    IF (NSIM4D == 0) THEN
      WRITE(NULOUT,*) 'RAINGG_PUT_TL: TIME STEP ',NSTEP,' LINKED TO TIME SLOT ',ITS, &
                    & ' FOR REPORT TYPE ',KREPTYP(IACCL),' (',KACCL(IACCL),'h accum.), ILEN=',ILEN
    ENDIF

    DO JOBS = 1,ILEN
      ! Grid point index
      JROF = ROBHDR(JOBS,MDB_GP_NUMBER)

      ROBHDR (JOBS,MDB_REPORT_RRFLAG) = KRAINGG_BUF (JROF,IACCL)  ! Status flag

      ICMBDY=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
      DO JBODY=1,ICMBDY
        IBODY = MLNKH2B(JOBS)+(JBODY-1)
        IVNM  = ROBODY(IBODY,MDBVNM)
        IF (IVNM == VARNO%LNPRC) THEN
          !* 4D-VAR q/c
          IF (.NOT. RAINGG_OK (INT(ROBHDR (JOBS,MDB_REPORT_RRFLAG)))) THEN
            ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(IBODY,MDBDSTA))
          ELSE
            ! Set fixed observation error (log-space)
            IF ( BTEST( INT(ROBHDR(JOBS,MDB_REPORT_RRFLAG)), RAINGG_PASSIVE) ) THEN
              ! Passive monitoring case (inflated error)
              ZOBSERR = 100._JPRB
            ELSE
              ! Active case
              ZOBSERR = 0.05_JPRB
!LLL              ZOBSERR = 0.10_JPRB
            ENDIF
            ZREPERR = ROBODY (IBODY,MDBRER)  ! RR Obs representativity error
            ROBODY (IBODY,MDB_RRVALUETL) = PRAINGG_RR_BUF_TL (JROF,IACCL) ! RR TL
            ROBODY (IBODY,MDBFOE) = SQRT(ZOBSERR**2 + ZREPERR**2)  ! Final RR Obs error
          ENDIF
        ENDIF
      ENDDO
    ENDDO

    CALL PUTDB('RAINGG_PUT_RR', 0, IRET, INFO, 0, ZINFO, 0)

  ! Loop over possible accumulation lengths
  ENDDO

ELSE
  IF (NSIM4D == 0) WRITE(NULOUT,*) 'RAINGG_PUT_TL: NO MATCHING TIME SLOT FOUND FOR TIME STEP ',NSTEP
ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('RAINGG_PUT_TL',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE RAINGG_PUT_TL
