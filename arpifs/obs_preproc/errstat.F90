SUBROUTINE ERRSTAT(KOBTYP,KOBSQNO,KCDTYP,KCDSQNO,PLAT,PLON,PTIMDIF,&
                  &KVNM,KSTAT,PPRES,PPRL,&
                  &PPERR,POERR,PFERR,PWEIGHT)

!**** SUBROUTINE DRIBUIN - PROCESS INPUT DRIBU

!        D. VASILJEVIC     ECMWF     13/12/00 (original 04/07/94)

!     PURPOSE
!     -------

!        PROCESS INPUT DRIBU

!**   INTERFACE
!     ---------

!        CALL ERRSTAT(KOBTYP,KOBSQNO,KCDTYP,KCDSQNO,PLAT,PLON,PTIMDIF,
!                     KVNM,KSTAT,PPRES,PPRL,
!                     PPERR,POERR,PFERR,PWEIGHT)
!     WHERE:
!            KOBTYP  = OBS. TYPE
!            KCDTYP  = CODE TYPE
!            KOBSQNO = OBS. TYPE SQ. NO.
!            KCDSQNO = CODE TYPE SQ. NO.
!            PLAT    = LAT.
!            PLON    = LAT.
!            PTIMDIF = TIME DIFFERENCE
!            KVNM    = VARIABLE NO.
!            KSTAT   = STATUS
!            PPRES   = PRESSURE
!            PPRL    = REFERENCE LEVEL PRESSURE
!            PPERR   = PERSISTENCE ERROR
!            POERR   = OBSERVATION ERROR
!            PFERR   = FINAL OBSERVATION ERROR
!            PWEIGHT = WEIGHTING FACTOR

!        ERRSTAT IS CALLED BY SUBROUTINE ????????

!     METHOD
!     ------


!     EXTERNALS
!     ---------

!        OBSPERR  - OBS. PRSISTENCE ERROR
!        OBSERR   - OBS. ERROR
!        FINOERR  - FINAL OBS. ERROR

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMANCS  , ONLY : NMDI     ,RMDI     ,RDEGREES ,RADIANS  ,&
            &         RNLATLIM ,RSLATLIM ,RELONLIM ,RWLONLIM ,&
            &         RMINPHOU ,RREDPERR ,EPSMAC   ,RPAPM    ,&
            &         RKELVN   ,RREDPEW1 ,RREDPEW2 ,&
            &         RTICE    ,RTWAT    ,R2ES     ,R3IES    ,&
            &         R3LES    ,R4IES    ,R4LES    ,RTT
USE YOMMKODB , ONLY : LERRPERS
USE YOMLUN   , ONLY : NULOUT


!-----------------------------------------------------------------------


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCDSQNO
INTEGER_M :: KCDTYP
INTEGER_M :: KOBSQNO
INTEGER_M :: KOBTYP
INTEGER_M :: KVNM
INTEGER_M :: KSTAT

!     LOCAL LOGICAL SCALARS
LOGICAL LLMESAGE


!-----------------------------------------------------------------------


!     DUMMY REAL SCALARS
REAL_B :: PDD, PFF, PCONF, PTARG
REAL_B :: PLAT, PLON, PTIMDIF, PPRES, PPRL, PPERR, POERR, PFERR, PWEIGHT


!-----------------------------------------------------------------------

#include "fcobs.h"
#include "stmfun_ifs.h"

!*

!        1.             PRESET
!                       ------

LLMESAGE = .FALSE.

!*
!-----------------------------------------------------------------------

!        2.             ERROR STATISTICS
!                       ----------------


!*          2.1         PERSISTENCE ERROR

    IF(LERRPERS)      THEN
      CALL OBSPERR(KVNM,PPRES,PPRL,&
       &KOBTYP,KCDTYP,PLAT,PLON,PTIMDIF,&
       &PWEIGHT,PPERR)
      IF(PPERR == RMDI)        THEN
        WRITE(NULOUT,'(''0ERRSTAT; PERSISTENCE ERROR'',&
         &'' NOT ASSIGNED,'',&
         &'' HENCE BODY ENTRY REJACTED:'')')
        KSTAT = ICHSTAT_REJECT( KSTAT )
        LLMESAGE = .TRUE.
      ENDIF
    ENDIF

!*          2.2         OBSERVATION ERROR

    CALL OBSERR(KVNM,KOBTYP,KOBSQNO,KCDTYP,KCDSQNO,PLAT,PLON,&
     &PPRES,PPRL,&
     &POERR)
    IF(POERR == RMDI)        THEN
      WRITE(NULOUT,'(''0ERRSTAT; OBSERVATION ERROR'',&
       &'' NOT ASSIGNED,'',&
       &'' HENCE BODY ENTRY REJECTED FOR:'')')
      KSTAT = ICHSTAT_REJECT( KSTAT )
      LLMESAGE = .TRUE.
    ENDIF

!*          2.3         FINAL OBSERVATION ERROR

    CALL FINOERR(PPERR,POERR,PFERR)
!*
!-----------------------------------------------------------------------

!        3.             IF OUTPUT MESSAGE; PRINT LAT/LON
!                       --------------------------------

3 CONTINUE
IF(LLMESAGE)           THEN
  WRITE(NULOUT,'(''    LAT         : '',F10.2)') PLAT
  WRITE(NULOUT,'(''    LON         : '',F10.2)') PLON
  WRITE(NULOUT,'(''    OBS TYPE    : '',I10)  ') KOBTYP
  WRITE(NULOUT,'(''    CODE TYPE   : '',I10)  ') KCDTYP
  WRITE(NULOUT,'(''    VARIABLE    : '',I10)  ') KVNM
  WRITE(NULOUT,'(''    PRESSURE    : '',F10.2)') PPRES
  WRITE(NULOUT,'(''    PRESSURE RL : '',F10.2)') PPRL
ENDIF
!*
!-----------------------------------------------------------------------

!        4.             RETURN
!                       ------

RETURN
END SUBROUTINE ERRSTAT
