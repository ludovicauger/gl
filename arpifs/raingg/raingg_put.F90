SUBROUTINE RAINGG_PUT(YDGEM, PRAINGG_RR_BUF, KRAINGG_BUF)

!*****RAINGG_PUT* - 4D-VAR RAIN GAUGE ASSIMILATION

!     P. Lopez   ECMWF   August 2012

!     PURPOSE.
!     -------
!     PUT RAIN GAUGE PRECIPITATION FROM GRID-POINT SPACE TO ODB

!**   INTERFACE.
!**   ---------
!**   *CALL* * RAINGG_PUT()*  (FROM GP_MODEL)

!     Explicit arguments :
!     --------------------

!     Modifications :
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!     -----------------------------------------------------------------------

USE YOMGEM    , ONLY : TGEM
USE PARKIND1  , ONLY : JPIM     ,JPRB
USE YOMHOOK   , ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE YOMVNMB   , ONLY : NVNUMB
USE YOMNMEV   , ONLY : NR1EVENT
USE YOMECTAB  , ONLY : NTSLVSTST
USE YOMRAINGG , ONLY : RAINGG_OK, RAINGG_PASSIVE, NACCLX, KACCL, KREPTYP
USE YOMLUN    , ONLY : NULOUT
USE YOMCT3    , ONLY : NSTEP
USE YOMDIMO   , ONLY : NACTIM
USE YOMCT0    , ONLY : LSCREEN
USE VARNO_MODULE, ONLY : VARNO
USE YOMVAR    , ONLY : NSIM4D

IMPLICIT NONE

TYPE(TGEM) , INTENT(INOUT) :: YDGEM
REAL(KIND=JPRB)   ,INTENT(IN) :: PRAINGG_RR_BUF (YDGEM%NGPTOT,NACCLX)
INTEGER(KIND=JPIM),INTENT(IN) :: KRAINGG_BUF    (YDGEM%NGPTOT,NACCLX)

INTEGER(KIND=JPIM) :: JOBS

INTEGER(KIND=JPIM) :: IRET, IVNM, ITS, IITS, ILEN, JBODY, IBODY, JROF
INTEGER(KIND=JPIM) :: INFO(2)
INTEGER(KIND=JPIM) :: ICMBDY, IACCL
REAL(KIND=JPRB) :: ZINFO(0), ZOBSERR, ZREPERR
REAL(KIND=JPRB) :: ZCOEFF(3,NACCLX), ZMEANRR

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! Apr-May 2011 coefficients for third-degree order polynomial bias correction
! of RR6h, RR12h and RR24h (points that are rainy in EITHER BG OR OB).
! Based on offline computations of obs-model departures from  forecasts from
! a control T511 L91 4D-Var experiment with SYNOP pressure obs only (fkhu).
DATA ZCOEFF / -0.5867_JPRB, 1.5208_JPRB, -0.5977_JPRB,&! RR6h
            & -0.2105_JPRB, 0.4536_JPRB, -0.0109_JPRB,&! RR12h
            & -0.2184_JPRB, 0.6790_JPRB, -0.2183_JPRB /   ! RR24h

#include "getdb.h"
#include "putdb.h"

#include "fcobs.func.h"
#include "openmp_obs.h"

!====================================================================================

IF (LHOOK) CALL DR_HOOK('RAINGG_PUT',0,ZHOOK_HANDLE)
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
      WRITE(NULOUT,*) 'RAINGG_PUT: TIME STEP ',NSTEP,' LINKED TO TIME SLOT ',ITS, &
                      & ' FOR REPORT TYPE ',KREPTYP(IACCL),' (',KACCL(IACCL),'h accum.), ILEN=',ILEN
    ENDIF

    DO JOBS = 1,ILEN
      ! Grid point index
      JROF = ROBHDR(JOBS,MDB_GP_NUMBER)

      ROBHDR (JOBS,MDB_REPORT_RRFLAG) = KRAINGG_BUF (JROF,IACCL)  ! Status flag

      IF (.NOT. RAINGG_OK (INT(ROBHDR (JOBS,MDB_REPORT_RRFLAG)))) THEN
        ROBHDR (JOBS,MDBRST)  = ZCHSTAT_REJECT (ROBHDR (JOBS,MDBRST))
        ROBHDR (JOBS,MDBREV1) = ZCHEV1 (ROBHDR (JOBS,MDBREV1),NR1EVENT%QC_FAILED)
      ENDIF

      ICMBDY=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
      DO JBODY=1,ICMBDY
        IBODY = MLNKH2B(JOBS)+(JBODY-1)
        IVNM  = ROBODY(IBODY,MDBVNM)
        IF (IVNM == VARNO%LNPRC) THEN
          !* 4D-VAR q/c
          IF (.NOT. RAINGG_OK (INT(ROBHDR (JOBS,MDB_REPORT_RRFLAG)))) THEN
            ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT(ROBODY(IBODY,MDBDSTA))
          ELSE
            ! Set fixed observation error (in log-space; to be added to representativity error)
            IF ( BTEST( INT(ROBHDR(JOBS,MDB_REPORT_RRFLAG)), RAINGG_PASSIVE) ) THEN
              ! Passive monitoring case (inflated error)
              ZOBSERR = 100._JPRB
            ELSE
              ! Active case
              ZOBSERR = 0.05_JPRB
!LLL              ZOBSERR = 0.10_JPRB
            ENDIF
            ZREPERR = ROBODY (IBODY,MDBRER)                           ! RR Obs representativity error
            ROBODY (IBODY,MDB_RRVALUE) = PRAINGG_RR_BUF (JROF,IACCL)  ! RR FG
            ROBODY (IBODY,MDBOER) = ZOBSERR                           ! Initial RR Obs error
            ROBODY (IBODY,MDBFOE) = SQRT(ZOBSERR**2 + ZREPERR**2)     ! Final RR Obs error
            IF (LSCREEN) THEN
              ! Average precip between obs and first-guess (in log(RR+1) space)
              ZMEANRR = 0.5_JPRB*(ROBODY (IBODY,MDBVAR) + PRAINGG_RR_BUF (JROF,IACCL))
              ! Bias correction (polynomial fit) in log(RR+1) space
              ROBODY (IBODY,MDBTORB)= ZCOEFF(1,IACCL) * ZMEANRR &
                                  & + ZCOEFF(2,IACCL) * ZMEANRR**2 &
                                  & + ZCOEFF(3,IACCL) * ZMEANRR**3
!LLL Test with no bias correction (other than for wind-induced bias)
!LLL           ROBODY (IBODY,MDBTORB)= 0.0_JPRB
            ENDIF
          ENDIF
        ENDIF
      ENDDO
    ENDDO

    CALL PUTDB('RAINGG_PUT_RR', 0, IRET, INFO, 0, ZINFO, 0)

  ! Loop over possible accumulation lengths
  ENDDO

ELSE
  IF (NSIM4D == 0) WRITE(NULOUT,*) 'RAINGG_PUT: NO MATCHING TIME SLOT FOUND FOR TIME STEP ',NSTEP
ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('RAINGG_PUT',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE RAINGG_PUT
